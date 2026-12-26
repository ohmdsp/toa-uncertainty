# Time-of-arrival uncertainty

MATLAB/Octave code that simulates the error in measuring the time difference of
arrival (TDOA) of a pulse at two receivers. All data is simulated. No toolboxes
are needed.

The paper with the formulas and results is
[Time-of-Arrival Detection Uncertainty](Time_of_Arrival_Detection_Uncertainty.pdf).
A shorter version is in this
[blog post](https://ohmdsp.github.io/time-of-arrival-uncertainty/).

## Methods compared

| Method | Signal known? | How it works |
| --- | --- | --- |
| Leading edge | No | Time when the envelope crosses half the pulse amplitude |
| Matched filter | Yes | Correlation peak against the known pulse |
| Cross-correlation | No | Correlation peak between the two received signals |

## Run it

```matlab
toa_sim                    % 500 trials per point, both pulses, with plots
toa_sim(50)                % fewer trials, faster
r = toa_sim(200, 1, 0:5:30);   % first pulse only, chosen SNRs in dB
```

The two pulses are random BPSK chips with BT = 32 (5 MHz, 6.4 us) and BT = 1000
(10 MHz, 100 us). For each SNR it prints the simulated error, the error predicted
by theory, and the percentage of trials that missed by more than 1/B. Plots are
drawn only when both pulses are run.

## Limits

- Both receivers have the same SNR in the simulation. The formula in the code also
  handles different SNRs.
- Multipath, clock errors and frequency offsets between receivers are not included.
- The leading-edge formula is approximate. The slope of the edge changes with the
  chip pattern.

## License and credit

The code is free to use under the [MIT License](LICENSE). Keep the copyright
notice if you copy or adapt it. The license covers the code. The paper is
copyright David Ohm.

If this work helps with a paper, report or product, please cite it:

> D. Ohm, "Time-of-Arrival Detection Uncertainty," 2020.
> https://github.com/ohmdsp/toa-uncertainty
