# Strip preconditioner of the linear response

`run.sh` runs the checks of the radial Fourier preconditioner for the linear
response in an annular strip and measures its time and memory on 1, 2 and 4
threads. All cases are analytic and built in the test program
([method and reference cases](../../docs/response-strip-jets.md)).

```sh
benchmarks/response-strip/run.sh ABSOLUTE_OUTPUT_DIRECTORY
```

The script needs Linux (`lscpu`, GNU `time`) and a configured `build`
directory. It writes `hardware.txt`, and per run a `.log` file with the times
and a `.resources` file with the memory. No other code is compared.
