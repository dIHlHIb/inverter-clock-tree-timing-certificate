# Per-level timing

Exact conversions from [the shared check](evidence/clock.txt) and [the comparison](evidence/separate.txt).
All times are ps. Arrival is from the source midpoint. Local delay is from the parent midpoint.
The 800 and 850 mV progress deadlines use the start of the launch.
The final column gives the lower progress rate in the midpoint band, in mV/ps.

## Rising launch

| Level | Output | Arrival min | Arrival max | Local min | Local max | By 800 | By 850 | Rate |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|
| 1 | fall | 9.990950 | 16.965366 | 7.382535 | 17.129750 | 37.061368 | 39.175127 | 9.815 |
| 2 | rise | 21.841109 | 45.313750 | 10.653377 | 28.722599 | 76.952209 | 85.720093 | 7.174 |
| 3 | fall | 31.554202 | 70.804064 | 6.711540 | 26.716347 | 94.024813 | 96.736463 | 9.502 |
| 4 | rise | 43.649859 | 102.497834 | 10.560675 | 35.086864 | 134.989985 | 144.424302 | 7.097 |
| 5 | fall | 53.353809 | 128.393262 | 6.711561 | 28.573410 | 151.736185 | 154.467625 | 9.503 |
| 6 | rise | 65.450276 | 160.200551 | 10.561950 | 36.693541 | 192.702729 | 202.130121 | 7.104 |
| 7 | fall | 75.162630 | 186.080500 | 6.715609 | 29.160984 | 209.417831 | 212.146693 | 9.527 |
| 8 | rise | 87.318511 | 217.636648 | 10.607845 | 36.966145 | 249.956985 | 259.164506 | 7.309 |
| 9 | fall | 97.387605 | 242.577968 | 6.835089 | 28.356253 | 265.672277 | 268.273044 | 10.412 |
| 10 | rise | 111.611186 | 271.150025 | 12.382783 | 33.443834 | 299.928579 | 304.507766 | 12.359 |

Adding local maxima gives 300.849727 ps. The full schedule saves 29.699702 ps.
The comparison with separate guards gives an upper delay of 268.326757 ps.
Sharing adds 2.823268 ps to that bound.
The all-sink skew bound is 159.538839 ps. The sibling bound is 21.061051 ps.

## Falling launch

| Level | Output | Arrival min | Arrival max | Local min | Local max | By 800 | By 850 | Rate |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|
| 1 | rise | 13.045896 | 24.695097 | 12.162871 | 24.706954 | 53.712659 | 60.635001 | 7.239 |
| 2 | fall | 22.727852 | 48.732310 | 7.043088 | 24.361590 | 71.524469 | 74.142912 | 9.859 |
| 3 | rise | 34.840271 | 79.988239 | 10.557573 | 33.684943 | 112.434278 | 121.621050 | 7.093 |
| 4 | fall | 44.543809 | 105.841688 | 6.711391 | 28.124007 | 129.156537 | 131.878687 | 9.502 |
| 5 | rise | 56.638635 | 137.624855 | 10.560696 | 36.194024 | 170.129423 | 179.563039 | 7.098 |
| 6 | fall | 66.343774 | 163.526094 | 6.712162 | 29.026196 | 186.868438 | 189.599580 | 9.507 |
| 7 | rise | 78.449370 | 195.296830 | 10.568998 | 37.144844 | 227.772985 | 237.168992 | 7.133 |
| 8 | fall | 88.199573 | 221.049256 | 6.733851 | 29.228843 | 244.358061 | 247.074115 | 9.643 |
| 9 | rise | 100.570468 | 251.436791 | 10.780131 | 35.946004 | 282.591073 | 290.332220 | 8.460 |
| 10 | fall | 112.229514 | 275.647392 | 7.863221 | 27.282346 | 298.884742 | 301.305101 | 11.945 |

Adding local maxima gives 305.699751 ps. The full schedule saves 30.052359 ps.
The comparison with separate guards gives an upper delay of 271.001560 ps.
Sharing adds 4.645832 ps to that bound.
The all-sink skew bound is 163.417878 ps. The sibling bound is 19.419125 ps.

Each range is an enclosure. No attainability of either endpoint is assumed.
