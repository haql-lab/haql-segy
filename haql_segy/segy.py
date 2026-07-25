"""SEG-Y seismic data reader for oil & gas geophysics (revised)."""
import struct
import math
from dataclasses import dataclass, field
from typing import Optional


def _ebcdic_to_ascii(data: bytes) -> str:
    """Convert EBCDIC to ASCII using cp1047 codec."""
    try:
        import codecs
        return codecs.decode(data, 'cp1047').rstrip('\x00').rstrip()
    except Exception:
        return data.decode('ascii', errors='replace').rstrip('\x00').rstrip()


def _ibm2ieee(raw: int) -> float:
    """Convert 4-byte IBM 370 floating point to Python float."""
    sign = (raw >> 31) & 1
    exponent = (raw >> 24) & 0x7f
    mantissa = raw & 0x00ffffff
    if exponent == 0 and mantissa == 0:
        return 0.0
    value = math.ldexp(mantissa / (1 << 24), (exponent - 64) * 4)
    return -value if sign else value


@dataclass
class TraceHeader:
    trace_seq: int = 0
    reel_seq: int = 0
    field_record: int = 0
    trace_number: int = 0
    energy_source: int = 0
    cdp: int = 0
    cdp_trace: int = 0
    shot_id: int = 0
    shot_point: int = 0
    receiver_elev: int = 0
    source_elev: int = 0
    source_depth: int = 0
    datum_elev: int = 0
    water_depth: int = 0
    scaler: int = 0
    coord_scaler: int = 0
    source_x: int = 0
    source_y: int = 0
    group_x: int = 0
    group_y: int = 0
    coord_units: int = 0
    delay: int = 0
    sample_interval: int = 0
    num_samples: int = 0


@dataclass
class SegyFile:
    text_header: str = ""
    binary_header: dict = field(default_factory=dict)
    traces: list[TraceHeader] = field(default_factory=list)
    data: list[list[float]] = field(default_factory=list)

    def __post_init__(self):
        if not self.traces and self.data:
            self.traces = [TraceHeader() for _ in range(len(self.data))]


class SegyReader:
    def __init__(self, path: str):
        self.path = path

    def read(self) -> SegyFile:
        with open(self.path, 'rb') as f:
            raw = f.read()

        sgy = SegyFile()
        offset = 0

        # Text header (3200 bytes EBCDIC)
        sgy.text_header = _ebcdic_to_ascii(raw[offset:offset + 3200])
        offset += 3200

        # Binary header (400 bytes)
        bh = {}
        bh['job_id'] = struct.unpack('>i', raw[offset:offset + 4])[0]
        bh['line_number'] = struct.unpack('>i', raw[offset + 4:offset + 8])[0]
        bh['reel_number'] = struct.unpack('>i', raw[offset + 8:offset + 12])[0]
        bh['num_traces'] = struct.unpack('>h', raw[offset + 12:offset + 14])[0]
        bh['aux_traces'] = struct.unpack('>h', raw[offset + 14:offset + 16])[0]
        bh['sample_interval'] = struct.unpack('>h', raw[offset + 16:offset + 18])[0]
        bh['sample_interval_orig'] = struct.unpack('>h', raw[offset + 18:offset + 20])[0]
        bh['num_samples'] = struct.unpack('>h', raw[offset + 20:offset + 22])[0]
        bh['data_sample_format'] = struct.unpack('>h', raw[offset + 24:offset + 26])[0]
        bh['measurement_system'] = struct.unpack('>h', raw[offset + 26:offset + 28])[0]
        sgy.binary_header = bh
        offset += 400

        fmt = bh.get('data_sample_format', 5)
        ns = bh.get('num_samples', 0)
        nt = bh.get('num_traces', 0)

        if nt == 0 or ns == 0:
            # Try to determine from file size
            remaining = len(raw) - offset
            # Each trace = 240 header + ns * 4 bytes
            bytes_per_sample = 4
            trace_size = 240 + ns * bytes_per_sample
            if trace_size > 0 and remaining > 0:
                nt_est = remaining // trace_size
            else:
                nt_est = 1
            nt = nt_est
            sgy.binary_header['num_traces'] = nt

        for t in range(nt):
            if offset + 240 > len(raw):
                break
            th = TraceHeader()
            th.trace_seq = struct.unpack('>i', raw[offset:offset + 4])[0]
            th.reel_seq = struct.unpack('>i', raw[offset + 4:offset + 8])[0]
            th.field_record = struct.unpack('>i', raw[offset + 8:offset + 12])[0]
            th.trace_number = struct.unpack('>i', raw[offset + 12:offset + 16])[0]
            th.cdp = struct.unpack('>i', raw[offset + 20:offset + 24])[0]
            th.cdp_trace = struct.unpack('>i', raw[offset + 24:offset + 28])[0]
            th.scaler = struct.unpack('>h', raw[offset + 68:offset + 70])[0]
            th.coord_scaler = struct.unpack('>h', raw[offset + 70:offset + 72])[0]
            th.source_x = struct.unpack('>i', raw[offset + 72:offset + 76])[0]
            th.source_y = struct.unpack('>i', raw[offset + 76:offset + 80])[0]
            th.group_x = struct.unpack('>i', raw[offset + 80:offset + 84])[0]
            th.group_y = struct.unpack('>i', raw[offset + 84:offset + 88])[0]
            th.coord_units = struct.unpack('>h', raw[offset + 88:offset + 90])[0]
            th.delay = struct.unpack('>h', raw[offset + 108:offset + 110])[0]
            th.sample_interval = struct.unpack('>h', raw[offset + 114:offset + 116])[0]
            th.num_samples = struct.unpack('>h', raw[offset + 120:offset + 122])[0]
            sgy.traces.append(th)
            offset += 240

            # Read trace data
            ns_override = th.num_samples if th.num_samples > 0 else ns
            if ns_override == 0:
                ns_override = int(math.sqrt(len(raw)))  # guess
            trace_data: list[float] = []
            for s in range(ns_override):
                if offset + 4 > len(raw):
                    break
                word = raw[offset:offset + 4]
                if fmt == 1:
                    val = _ibm2ieee(struct.unpack('>I', word)[0])
                elif fmt == 2:
                    val = float(struct.unpack('>i', word)[0])
                elif fmt == 5:
                    val = struct.unpack('>f', word)[0]
                else:
                    val = struct.unpack('>f', word)[0]  # default IEEE
                trace_data.append(val)
                offset += 4
            sgy.data.append(trace_data)

        return sgy

    def read_trace_headers(self) -> list[TraceHeader]:
        """Fast read: trace headers only."""
        with open(self.path, 'rb') as f:
            f.seek(3600)  # skip textual + binary headers
            raw = f.read()
        headers: list[TraceHeader] = []
        offset = 0
        while offset + 240 <= len(raw):
            th = TraceHeader()
            th.trace_seq = struct.unpack('>i', raw[offset:offset + 4])[0]
            th.cdp = struct.unpack('>i', raw[offset + 20:offset + 24])[0]
            headers.append(th)
            # Skip trace data — we need to know samples per trace
            # Try to get from binary header offset
            ns = struct.unpack('>h', raw[offset + 120:offset + 122])[0]
            if ns == 0:
                ns = 100  # guess
            offset += 240 + ns * 4
        return headers


def generate_sample_segy(path: str, num_traces: int = 24,
                         num_samples: int = 100) -> str:
    """Generate a simple synthetic SEG-Y file for testing (IEEE float)."""
    from struct import pack
    with open(path, 'wb') as f:
        # Text header (3200 bytes) — ASCII padded with spaces
        text = f"  SAMPLE SEG-Y FILE  {num_traces} TRACES  {num_samples} SAMPLES".ljust(3200)
        f.write(text.encode('ascii'))

        # Binary header (400 bytes)
        bh = bytearray(400)
        struct.pack_into('>i', bh, 0, 1)      # job_id
        struct.pack_into('>h', bh, 12, num_traces)  # num_traces
        struct.pack_into('>h', bh, 20, num_samples)  # num_samples
        struct.pack_into('>h', bh, 24, 5)      # data_sample_format = IEEE float
        f.write(bh)

        # Write traces
        for tr in range(num_traces):
            # Trace header (240 bytes)
            th = bytearray(240)
            struct.pack_into('>i', th, 0, tr + 1)        # trace_seq
            struct.pack_into('>i', th, 4, tr + 1)        # reel_seq
            struct.pack_into('>i', th, 8, tr + 1)        # field_record
            struct.pack_into('>h', th, 114, 4000)        # sample_interval (4000 μs)
            struct.pack_into('>h', th, 120, num_samples) # num_samples
            f.write(th)

            # Trace data (IEEE float)
            import math
            for s in range(num_samples):
                t = s / num_samples
                freq = 20 + tr * 2
                amp = 1000 * (1 - tr / num_traces)
                val = amp * math.sin(2 * math.pi * freq * t)
                f.write(pack('>f', val))

    return path