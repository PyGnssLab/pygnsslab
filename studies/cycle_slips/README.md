# Cycle slips in sparse data

With several minutes between the epochs and an active ionosphere the geometry-free test of
`preprocess.cycle_slip.detect_cycle_slips` took changes of the ionosphere for cycle slips. The satellite got a new
arc, the next step was compared with the wide limit for the first step of an arc, exceeded it as well, and so on: arcs
of fewer than three epochs are not used, so good satellites were lost.

A slip happens once, a new rate of the ionosphere goes on. Since version 0.5.1 a jump in data with more than 45 seconds
between the epochs (`SlipConfig.gf_look_ahead`) is a slip only if it also disagrees with the following step.

| file | tests |
|---|---|
| `sparse.py` | false alarms and missed slips: 30-second data thinned out, eight stations on three days |
| `positions.py` | PPP with GPS and Galileo against the coordinates of CODE, six stations on four days |

```
python sparse.py --jobs 4 > results/sparse.txt
python positions.py --jobs 4 > results/positions.txt
python positions.py --jobs 4 --slips > results/positions_slips.txt
```

The rule was chosen with KOUR, POTS and KIRU on 2024-10-15. `positions.py` uses other days.

## False alarms

Where the detection at 30 seconds finds an unbroken arc, the thinned data have no slip either.

| interval | new arcs per 1000 steps without a slip: before | now | observations lost: before | now |
|---:|---:|---:|---:|---:|
| 30 s | 0.1 | 0.1 | 0.0 % | 0.0 % |
| 60 s | 10.8 | 1.7 | 1.1 % | 0.2 % |
| 120 s | 44.8 | 6.9 | 4.8 % | 0.7 % |
| 300 s | 162.8 | 32.8 | 17.0 % | 3.4 % |

The worst case is Kourou (French Guiana) on 2024-10-15 with one epoch every five minutes: 30 % of the observations were
lost, now 9 %.

## Missed slips

The price: small slips are missed more often. Share of added slips after which a new arc starts at once, away from
the start of an arc:

| cycles on the two frequencies | 120 s: before | now | 300 s: before | now |
|---|---:|---:|---:|---:|
| 1, 0 | 84 % | 73 % | 80 % | 52 % |
| 1, 1 | 46 % | 25 % | 33 % | 8 % |
| 9, 7 | 80 % | 73 % | 83 % | 75 % |
| 10, 0 | 100 % | 100 % | 100 % | 100 % |

Part of the old values is chance, because at 300 seconds every sixth step got a new arc anyway. Comparing the step with
the mean of the steps before and after it, and extrapolating the rate backwards at the start of an arc, were tried as
well; at three stations on one day they found mostly 2 to 6 % more of the small slips, with as many false alarms or
slightly more, and were not worth their complexity.

At 30 seconds looking ahead would only hide small slips: there it is not used, and all results stay the same.

