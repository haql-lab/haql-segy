# haql-segy — SEG-Y Seismic Data Reader

Zero-dependency SEG-Y file reader for exploration seismology.

## Usage

```python
from haql_segy import SegyReader, generate_sample_segy

# Read real SEG-Y
sgy = SegyReader("survey.sgy").read()
print(f"Traces: {len(sgy.traces)}")
print(f"Samples/trace: {len(sgy.data[0])}")
print(f"Format: {sgy.binary_header['data_sample_format']}")

# Access trace data
first_trace = sgy.data[0]
cdp = sgy.traces[0].cdp

# Generate sample for testing
generate_sample_segy("test.sgy", num_traces=24, num_samples=200)
```

## Supported Formats

| Code | Format | Status |
|------|--------|--------|
| 1 | IBM float (4-byte) | ✓ |
| 2 | 4-byte integer | ✓ |
| 5 | IEEE float (4-byte) | ✓ |

## Data Access

```python
sgy.text_header          # Textual header (3200 bytes)
sgy.binary_header        # Binary header dict
sgy.traces               # List of TraceHeader
sgy.data                 # List of trace samples

# Fast header-only read
headers = SegyReader("file.sgy").read_trace_headers()
```

## Repository

```
haql-lab/haql-segy
```

## License

MIT. See [LICENSE](LICENSE).
