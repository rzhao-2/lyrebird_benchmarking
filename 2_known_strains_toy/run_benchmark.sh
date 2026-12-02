#!/bin/bash

# Install all pixi environments up front so parallel snakemake jobs don't race to create them
pixi install --frozen --all

rm -rf benchmarks

# for i in `echo 32 8 1`; do rm -rf output* && pixi run --frozen snakemake -c 32 --configfile config-${i}threads.yaml; done
for i in `echo 1`; do rm -rf output* && PYTHONPATH=.. pixi run --frozen snakemake -c 32 --configfile config-${i}threads.yaml; done
