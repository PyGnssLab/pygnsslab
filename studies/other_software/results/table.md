### PPP, CODE final products

| static 24 h | median H / U [mm] | RMS E / N / U [mm] | fixed | without result |
|---|---:|---:|---:|---:|
| G: pygnsslab | 3.1 / 2.8 | 2.5 / 3.0 / 5.1 |  |  |
| G: RTKLIB 2.4.3 | 6.8 / 10.6 | 12.2 / 6.6 / 14.7 |  |  |
| G: RTKLIB-EX, development (BIA file) | 4.4 / 9.3 | 3.6 / 2.7 / 12.0 |  |  |
| GE: pygnsslab | 2.6 / 2.3 | 2.2 / 2.6 / 4.3 |  |  |
| GE: RTKLIB 2.4.3 | 7.9 / 8.1 | 13.6 / 9.5 / 19.3 |  |  |
| GE: RTKLIB-EX, development | 4.6 / 9.0 | 3.5 / 2.8 / 11.7 |  |  |
| GE integers: pygnsslab | 2.1 / 2.5 | 2.2 / 2.5 / 3.8 | 100 % |  |

| static 1 h | median H / U [mm] | RMS E / N / U [mm] | fixed | without result |
|---|---:|---:|---:|---:|
| G: pygnsslab | 18.3 / 14.0 | 28.8 / 9.6 / 31.7 |  |  |
| G: RTKLIB 2.4.3 | 41.1 / 32.7 | 80.0 / 52.7 / 143 |  |  |
| G: RTKLIB-EX, development (BIA file) | 21.0 / 30.0 | 33.9 / 15.1 / 38.8 |  |  |
| GE: pygnsslab | 14.6 / 11.4 | 19.8 / 8.0 / 24.9 |  |  |
| GE: RTKLIB 2.4.3 | 33.0 / 24.6 | 73.7 / 46.6 / 87.6 |  |  |
| GE: RTKLIB-EX, development | 15.0 / 19.1 | 48.5 / 14.5 / 30.6 |  |  |
| GE integers: pygnsslab | 3.6 / 7.9 | 4.1 / 4.4 / 12.0 | 100 % |  |

| forward | median H / U [mm] | RMS E / N / U [mm] | fixed | epochs with a position | without result |
|---|---:|---:|---:|---:|---:|
| G: pygnsslab | 12.5 / 16.8 | 32.4 / 41.0 / 101 |  | 100.0 % |  |
| G: RTKLIB 2.4.3 | 26.1 / 34.1 | 90.8 / 97.3 / 161 |  | 99.9 % |  |
| G: RTKLIB-EX, development | 14.2 / 20.8 | 392 / 286 / 220 |  | 100.0 % |  |
| GE: pygnsslab | 8.4 / 11.2 | 23.1 / 17.6 / 62.4 |  | 100.0 % |  |
| GE: RTKLIB 2.4.3 | 23.1 / 23.5 | 68.1 / 64.2 / 94.8 |  | 99.9 % |  |
| GE: RTKLIB-EX, development | 10.7 / 16.1 | 215 / 137 / 258 |  | 99.8 % |  |
| GE integers: pygnsslab | 5.8 / 9.3 | 20.4 / 16.4 / 60.7 | 99 % | 100.0 % |  |

| smoothed | median H / U [mm] | RMS E / N / U [mm] | fixed | epochs with a position | without result |
|---|---:|---:|---:|---:|---:|
| G: pygnsslab | 8.8 / 12.0 | 9.8 / 9.1 / 24.2 |  | 100.0 % |  |
| G: RTKLIB 2.4.3 | 21.0 / 28.9 | 79.9 / 73.4 / 111 |  | 99.9 % |  |
| G: RTKLIB-EX, development (BIA file) | 16.7 / 18.4 | 1246 / 2457 / 454 |  | 100.0 % |  |
| GE: pygnsslab | 6.9 / 8.6 | 7.3 / 7.7 / 19.1 |  | 100.0 % |  |
| GE: RTKLIB 2.4.3 | 19.9 / 20.9 | 60.0 / 43.5 / 65.3 |  | 99.9 % |  |
| GE: RTKLIB-EX, development | 15.4 / 17.0 | 3040 / 4119 / 2746 |  | 100.0 % |  |
| GE integers: pygnsslab | 5.8 / 8.4 | 6.8 / 7.3 / 18.1 | 100 % | 100.0 % |  |

### Baselines from 15 m to 92 km

| static 24 h | median H / U [mm] | RMS E / N / U [mm] | fixed | without result |
|---|---:|---:|---:|---:|
| G: pygnsslab | 2.9 / 2.9 | 2.9 / 3.3 / 8.9 | 100 % |  |
| G: RTKLIB 2.4.3 (estimated, hold) | 2.3 / 7.8 | 3.2 / 2.0 / 15.3 | 79 % |  |
| G: RTKLIB-EX 2.5.1 (estimated, hold) | 2.5 / 5.6 | 3.1 / 2.3 / 14.2 | 93 % |  |
| GE: pygnsslab | 2.6 / 7.7 | 2.8 / 3.0 / 10.1 | 100 % |  |
| GE: RTKLIB 2.4.3 (estimated, hold) | 2.5 / 6.8 | 3.3 / 1.9 / 15.0 | 57 % |  |
| GE: RTKLIB-EX 2.5.1 (estimated, hold) | 2.9 / 5.9 | 2.9 / 2.3 / 14.4 | 93 % |  |
| GREC: pygnsslab | 2.4 / 3.7 | 3.2 / 3.1 / 9.6 | 100 % |  |
| GREC: RTKLIB 2.4.3 (estimated, hold) | 2.4 / 6.8 | 2.7 / 1.9 / 15.5 | 57 % |  |
| GREC: RTKLIB-EX 2.5.1 (estimated) | 2.9 / 6.3 | 3.2 / 2.0 / 14.7 | 57 % |  |

| static 1 h | median H / U [mm] | RMS E / N / U [mm] | fixed | without result |
|---|---:|---:|---:|---:|
| G: pygnsslab | 5.2 / 10.4 | 4.8 / 5.5 / 21.9 | 93 % |  |
| G: RTKLIB 2.4.3 (estimated) | 4.6 / 10.6 | 15.4 / 15.2 / 49.5 | 74 % |  |
| G: RTKLIB-EX, development (estimated) | 4.6 / 10.3 | 11.0 / 17.7 / 55.0 | 86 % |  |
| GE: pygnsslab | 4.7 / 7.8 | 4.0 / 4.1 / 16.4 | 100 % |  |
| GE: RTKLIB 2.4.3 (estimated, hold) | 4.5 / 12.1 | 16.0 / 9.4 / 34.4 | 71 % |  |
| GE: RTKLIB-EX, development (estimated) | 4.0 / 10.2 | 13.2 / 9.8 / 38.7 | 83 % |  |
| GREC: pygnsslab | 4.6 / 8.6 | 6.9 / 5.3 / 14.8 | 93 % |  |
| GREC: RTKLIB 2.4.3 (estimated, hold) | 4.6 / 9.8 | 16.0 / 7.7 / 30.0 | 71 % |  |
| GREC: RTKLIB-EX, development (estimated) | 4.6 / 8.7 | 16.5 / 9.0 / 40.5 | 57 % |  |

| forward | median H / U [mm] | RMS E / N / U [mm] | fixed | epochs with a position | without result |
|---|---:|---:|---:|---:|---:|
| G: pygnsslab | 7.2 / 13.0 | 26.5 / 24.5 / 60.1 | 97 % | 100.0 % |  |
| G: RTKLIB 2.4.3 (estimated, hold) | 6.0 / 15.3 | 23.2 / 31.5 / 80.8 | 82 % | 99.9 % |  |
| G: RTKLIB-EX, development (estimated, hold) | 6.0 / 14.7 | 61998 / 179737 / 49503 | 94 % | 99.7 % |  |
| GE: pygnsslab | 6.2 / 10.2 | 30.3 / 20.4 / 42.8 | 98 % | 100.0 % |  |
| GE: RTKLIB 2.4.3 (estimated, hold) | 5.1 / 12.7 | 17.2 / 17.0 / 61.5 | 65 % | 99.9 % |  |
| GE: RTKLIB-EX 2.5.1 (estimated, hold) | 6.8 / 12.2 | 420757 / 237977 / 317590 | 85 % | 92.9 % |  |
| GREC: pygnsslab | 5.6 / 10.2 | 13.9 / 11.9 / 35.6 | 98 % | 100.0 % |  |
| GREC: RTKLIB 2.4.3 (estimated, hold) | 4.7 / 12.9 | 14.6 / 15.6 / 85.2 | 65 % | 99.9 % |  |
| GREC: RTKLIB-EX, development (simple) | 6.9 / 15.8 | 151584 / 141251 / 61630 | 63 % | 91.3 % |  |

| smoothed | median H / U [mm] | RMS E / N / U [mm] | fixed | epochs with a position | without result |
|---|---:|---:|---:|---:|---:|
| G: pygnsslab | 6.4 / 11.3 | 11.0 / 10.9 / 27.3 | 99 % | 100.0 % |  |
| G: RTKLIB 2.4.3 (estimated, hold) | 5.3 / 13.0 | 11.7 / 13.0 / 40.2 | 89 % | 99.9 % |  |
| G: RTKLIB-EX 2.5.1 (estimated, hold) | 6.6 / 14.2 | 1069 / 488 / 1296 | 39 % | 100.0 % |  |
| GE: pygnsslab | 5.4 / 9.2 | 7.8 / 8.2 / 20.7 | 100 % | 100.0 % |  |
| GE: RTKLIB 2.4.3 (estimated, hold) | 4.8 / 11.2 | 9.1 / 9.3 / 30.2 | 74 % | 99.9 % |  |
| GE: RTKLIB-EX 2.5.1 (estimated, hold) | 5.1 / 12.1 | 24942 / 2070 / 73697 | 64 % | 100.0 % |  |
| GREC: pygnsslab | 5.0 / 9.8 | 7.2 / 7.8 / 18.5 | 100 % | 100.0 % |  |
| GREC: RTKLIB 2.4.3 (estimated) | 4.7 / 10.8 | 11.9 / 11.3 / 26.1 | 56 % | 99.9 % |  |
| GREC: RTKLIB-EX 2.5.1 (estimated, hold) | 5.1 / 11.4 | 2368 / 3221 / 1571 | 35 % | 100.0 % |  |

### Position from the code alone

| every 30 s | median H / U [mm] | RMS E / N / U [mm] | epochs with a position | without result |
|---|---:|---:|---:|---:|
| G one frequency: pygnsslab | 994 / 1815 | 800 / 1801 / 3488 | 100.0 % |  |
| G one frequency: RTKLIB 2.4.3 | 1071 / 2032 | 920 / 1997 / 3662 | 100.0 % |  |
| G one frequency: RTKLIB-EX, development (BIA file) | 1068 / 2036 | 918 / 1997 / 3662 | 100.0 % |  |
| G two frequencies: pygnsslab | 657 / 1140 | 582 / 621 / 1705 | 100.0 % |  |
| G two frequencies: RTKLIB 2.4.3 | 720 / 1196 | 648 / 694 / 1834 | 100.0 % |  |
| G two frequencies: RTKLIB-EX, development (BIA file) | 701 / 1192 | 626 / 674 / 1783 | 100.0 % |  |
| GE one frequency: pygnsslab | 930 / 1543 | 740 / 1740 / 3298 | 100.0 % |  |
| GE one frequency: RTKLIB 2.4.3 | 1048 / 1821 | 848 / 1973 / 3574 | 100.0 % |  |
| GE one frequency: RTKLIB-EX, development (BIA file) | 1045 / 1807 | 847 / 1973 / 3574 | 100.0 % |  |
| GE two frequencies: pygnsslab | 468 / 800 | 384 / 388 / 1208 | 100.0 % |  |
| GE two frequencies: RTKLIB 2.4.3 | 500 / 929 | 463 / 470 / 1332 | 100.0 % |  |
| GE two frequencies: RTKLIB-EX, development (BIA file) | 473 / 868 | 438 / 446 / 1272 | 100.0 % |  |
