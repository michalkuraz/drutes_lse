# Triangular mesh results

Both DRUtES runs completed 1,464 hourly steps on 76,800 equal-area triangles. The table compares the outlet of the 600 km² catchment. Times are hour-ending model timestamps.

| Routing and mesh | Peak (m³/s) | Peak hour | Volume (m³) | RMSE vs. square grid (m³/s) |
|---|---:|---|---:|---:|
| Original squares | 58.1441 | 2001-07-24T11:00:00 | 63,493,829 | 0 |
| Triangles, original routing | 58.1441 | 2001-07-24T11:00:00 | 63,493,829 | 0 |
| Triangles, shared-edge routing | 57.6149 | 2001-07-24T14:00:00 | 63,455,849 | 0.9299 |

With the original routing, 0 of 8,784 hourly station discharges and 0 of 2,342,400 daily cell discharges exceeded the original benchmark tolerance versus square-grid DRUtES. The largest hourly differences were 0 m³/s versus square-grid DRUtES and 1.279e-13 m³/s versus mHM/mRM.

| Gauge | Square area (km²) | Triangle area (km²) | Square peak (m³/s) | Triangle peak (m³/s) | Peak shift (h) | Volume change (%) |
|---|---:|---:|---:|---:|---:|---:|
| W1 Western headwater | 23.078 | 31.664 | 1.2300 | 4.0522 | +1270 | +90.605 |
| W2 Western tributary | 206.438 | 206.453 | 20.1188 | 19.9781 | +1 | -0.154 |
| E1 Eastern headwater | 11.469 | 12.719 | 5.5851 | 6.1935 | +0 | +10.824 |
| E2 Eastern tributary | 45.422 | 45.750 | 12.9981 | 12.9858 | +1 | +0.163 |
| J Main confluence | 390.672 | 0.078 | 44.7830 | 0.0042 | -1274 | -99.988 |
| O Closure profile | 600.000 | 600.000 | 58.1441 | 57.6149 | +3 | -0.060 |

Following both tributaries to their actual confluence puts the triangular gauge 230.1 m from the original J location. Its contributing area is 391.836 km². The peak daily means there are 39.7282 m³/s on triangles and 39.5289 m³/s on squares. The 61-day daily-discharge RMSE is 0.2504 m³/s.
