# Verification

## Testing

```sh
rust/target/release/spades --test
python3 tests/real-data/run.py --spades rust/target/release/spades --fixture-dir /path/to/fixture-cache
```

Build with `--features legacy-bwa` for the pinned compatibility checks. The real-data runner compares output hashes for public E. coli isolate restart and yeast RNA-seq fixtures. See the [fixture guide](tests/real-data/README.md) for cache setup and [porting status](PORTING_STATUS.md) for the larger parity record.
