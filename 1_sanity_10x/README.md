To run these benchmarks, first install the pixi environments (defined in `pixi.toml` at the repository root). This installs the master environment (snakemake etc.) plus the per-tool environments used by the Snakefile rules:

```
pixi install --all
```

Then run the benchmarks with different numbers of threads
```
./run_benchmark.sh
```
