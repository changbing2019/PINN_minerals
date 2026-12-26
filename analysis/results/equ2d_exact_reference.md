# Semi-analytical 2-D equilibrium reference (exact transport + De Simoni) against CORE2D

Criteria (fixed in `analysis/acceptance.py`):

- `node_nrmse`: {'solute': 0.05, 'mineral': 0.1}
- `node_nse`: {'solute': 0.95, 'mineral': 0.9}
- `field_nrmse`: {'solute': 0.05, 'mineral': 0.1}
- `integral_rel_err`: 0.1
- `t50_rel_err`: 0.1
- `sign_agreement`: 1.0
- thresholds relaxed to 3× the CORE2D discretization error where that is larger
- mineral field NRMSE, ∫ΔM and sign agreement are scored without CORE2D's inflow nodes (x = min x, never reacted by CORE2D); all-node values are listed as info rows
- field NRMSE, the kinetic-signal ratio and the discretization estimate use the snapshots with t > 0 (CORE2D's t = 0 snapshot already holds inflow water on the inflow nodes); values with t = 0 are listed as info rows
- PINN field RMSE ≤ 1/3 of the kinetic-vs-equilibrium signal

## Summary

| case | checks | failed | verdict |
|---|---|---|---|
| E1-2D exact | 36 | 0 | **PASS** |
| E2-2D exact | 36 | 0 | **PASS** |
| E3-2D exact | 36 | 0 | **PASS** |

## E1-2D exact

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.00119 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.0118 | <= 0.1 | ✅ | t50 CORE2D 9.3 d, PINN 9.2 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.0006 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.00508 | <= 0.1 | ✅ | t50 CORE2D 18.3 d, PINN 18.2 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.000179 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.00102 | <= 0.1 | ✅ | t50 CORE2D 35.7 d, PINN 35.7 d |
| node NRMSE | B- | node 211 (x=2, y=0) | 0.00073 | <= 0.05 | ✅ |  |
| node NSE | B- | node 211 (x=2, y=0) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 211 (x=2, y=0) | 0.0125 | <= 0.1 | ✅ | t50 CORE2D 11.1 d, PINN 11.0 d |
| node NRMSE | B- | node 421 (x=4, y=0) | 0.000411 | <= 0.05 | ✅ |  |
| node NSE | B- | node 421 (x=4, y=0) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 421 (x=4, y=0) | 0.00282 | <= 0.1 | ✅ | t50 CORE2D 22.8 d, PINN 22.7 d |
| node NRMSE | B- | node 741 (x=7, y=1) | 0.000136 | <= 0.05 | ✅ |  |
| node NSE | B- | node 741 (x=7, y=1) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 741 (x=7, y=1) | 0.00244 | <= 0.1 | ✅ | t50 CORE2D 42.1 d, PINN 42.0 d |
| node NRMSE | C | node 211 (x=2, y=0) | 0.000957 | <= 0.05 | ✅ |  |
| node NSE | C | node 211 (x=2, y=0) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | C | node 211 (x=2, y=0) | 0.0122 | <= 0.1 | ✅ | t50 CORE2D 9.8 d, PINN 9.7 d |
| node NRMSE | C | node 421 (x=4, y=0) | 0.000496 | <= 0.05 | ✅ |  |
| node NSE | C | node 421 (x=4, y=0) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C | node 421 (x=4, y=0) | 0.00497 | <= 0.1 | ✅ | t50 CORE2D 19.7 d, PINN 19.6 d |
| node NRMSE | C | node 741 (x=7, y=1) | 0.000126 | <= 0.05 | ✅ |  |
| node NSE | C | node 741 (x=7, y=1) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C | node 741 (x=7, y=1) | 0.00126 | <= 0.1 | ✅ | t50 CORE2D 37.9 d, PINN 37.8 d |
| node NRMSE | AB | node 211 (x=2, y=0) | 0.000574 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 421 (x=4, y=0) | 3.24e-05 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 741 (x=7, y=1) | 4.11e-07 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.0041 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0111 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.00394 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.011 |  | info |  |
| field NRMSE | C | snapshots t > 0 | 0.00395 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | C | all snapshots | 0.011 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.0291 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0288 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.0288 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.0239 | <= 0.1 | ✅ | ∫ΔM CORE2D 26.73, PINN 26.09 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.07 |  | info | ∫ΔM CORE2D 30.7, PINN 32.85 |
| ΔM sign agreement | AB | 3192 significant points | 1 | >= 1 | ✅ |  |

## E2-2D exact

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.000493 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.0209 | <= 0.1 | ✅ | t50 CORE2D 11.5 d, PINN 11.3 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.000355 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.0112 | <= 0.1 | ✅ | t50 CORE2D 23.8 d, PINN 23.5 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.000232 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.00343 | <= 0.1 | ✅ | t50 CORE2D 43.0 d, PINN 43.1 d |
| node NRMSE | B-2 | node 211 (x=2, y=0) | 0.00104 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 211 (x=2, y=0) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 211 (x=2, y=0) | 0.0109 | <= 0.1 | ✅ | t50 CORE2D 9.8 d, PINN 9.6 d |
| node NRMSE | B-2 | node 421 (x=4, y=0) | 0.000539 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 421 (x=4, y=0) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 421 (x=4, y=0) | 0.005 | <= 0.1 | ✅ | t50 CORE2D 19.5 d, PINN 19.4 d |
| node NRMSE | B-2 | node 741 (x=7, y=1) | 0.000153 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 741 (x=7, y=1) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 741 (x=7, y=1) | 0.000572 | <= 0.1 | ✅ | t50 CORE2D 37.5 d, PINN 37.5 d |
| node NRMSE | C | node 211 (x=2, y=0) | 0.000957 | <= 0.05 | ✅ |  |
| node NSE | C | node 211 (x=2, y=0) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | C | node 211 (x=2, y=0) | 0.0122 | <= 0.1 | ✅ | t50 CORE2D 9.8 d, PINN 9.7 d |
| node NRMSE | C | node 421 (x=4, y=0) | 0.000496 | <= 0.05 | ✅ |  |
| node NSE | C | node 421 (x=4, y=0) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C | node 421 (x=4, y=0) | 0.00497 | <= 0.1 | ✅ | t50 CORE2D 19.7 d, PINN 19.6 d |
| node NRMSE | C | node 741 (x=7, y=1) | 0.000126 | <= 0.05 | ✅ |  |
| node NSE | C | node 741 (x=7, y=1) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C | node 741 (x=7, y=1) | 0.00126 | <= 0.1 | ✅ | t50 CORE2D 37.9 d, PINN 37.8 d |
| node NRMSE | A2B | node 211 (x=2, y=0) | 0.00015 | <= 0.1 | ✅ |  |
| node NRMSE | A2B | node 421 (x=4, y=0) | 1.04e-05 | <= 0.1 | ✅ |  |
| node NRMSE | A2B | node 741 (x=7, y=1) | 1.51e-07 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.00363 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0109 |  | info |  |
| field NRMSE | B-2 | snapshots t > 0 | 0.00405 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | B-2 | all snapshots | 0.0111 |  | info |  |
| field NRMSE | C | snapshots t > 0 | 0.00395 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | C | all snapshots | 0.011 |  | info |  |
| field NRMSE | A2B | snapshots t > 0, without the 21 inflow nodes | 0.0264 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | A2B | snapshots t > 0 | 0.0262 |  | info |  |
| field NRMSE (with t = 0, info) | A2B | all snapshots, without inflow nodes | 0.0262 |  | info |  |
| ∫ΔM relative error | A2B | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.0504 | <= 0.1 | ✅ | ∫ΔM CORE2D 11.44, PINN 10.86 |
| ∫ΔM relative error (all nodes, info) | A2B | t = 300 d | 0.0733 |  | info | ∫ΔM CORE2D 13.63, PINN 14.63 |
| ΔM sign agreement | A2B | 2236 significant points | 1 | >= 1 | ✅ |  |

## E3-2D exact

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.000738 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.0131 | <= 0.1 | ✅ | t50 CORE2D 11.1 d, PINN 11.0 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.000417 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.00595 | <= 0.1 | ✅ | t50 CORE2D 22.8 d, PINN 22.6 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.000132 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.0018 | <= 0.1 | ✅ | t50 CORE2D 42.0 d, PINN 41.9 d |
| node NRMSE | B- | node 211 (x=2, y=0) | 0.00121 | <= 0.05 | ✅ |  |
| node NSE | B- | node 211 (x=2, y=0) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 211 (x=2, y=0) | 0.0125 | <= 0.1 | ✅ | t50 CORE2D 9.2 d, PINN 9.1 d |
| node NRMSE | B- | node 421 (x=4, y=0) | 0.000615 | <= 0.05 | ✅ |  |
| node NSE | B- | node 421 (x=4, y=0) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 421 (x=4, y=0) | 0.00499 | <= 0.1 | ✅ | t50 CORE2D 18.2 d, PINN 18.1 d |
| node NRMSE | B- | node 741 (x=7, y=1) | 0.000188 | <= 0.05 | ✅ |  |
| node NSE | B- | node 741 (x=7, y=1) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 741 (x=7, y=1) | 0.00187 | <= 0.1 | ✅ | t50 CORE2D 35.6 d, PINN 35.5 d |
| node NRMSE | C+ | node 211 (x=2, y=0) | 0.000738 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 211 (x=2, y=0) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 211 (x=2, y=0) | 0.0131 | <= 0.1 | ✅ | t50 CORE2D 11.1 d, PINN 11.0 d |
| node NRMSE | C+ | node 421 (x=4, y=0) | 0.000417 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 421 (x=4, y=0) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 421 (x=4, y=0) | 0.00595 | <= 0.1 | ✅ | t50 CORE2D 22.8 d, PINN 22.6 d |
| node NRMSE | C+ | node 741 (x=7, y=1) | 0.000132 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 741 (x=7, y=1) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 741 (x=7, y=1) | 0.0018 | <= 0.1 | ✅ | t50 CORE2D 42.0 d, PINN 41.9 d |
| node NRMSE | AB | node 211 (x=2, y=0) | 0.00069 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 421 (x=4, y=0) | 3.79e-05 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 741 (x=7, y=1) | 1.03e-06 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.00394 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.011 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.00411 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0111 |  | info |  |
| field NRMSE | C+ | snapshots t > 0 | 0.00394 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | C+ | all snapshots | 0.011 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.0325 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0321 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.0322 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.0166 | <= 0.1 | ✅ | ∫ΔM CORE2D 25.37, PINN 24.95 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.0805 |  | info | ∫ΔM CORE2D 29.03, PINN 31.37 |
| ΔM sign agreement | AB | 3329 significant points | 1 | >= 1 | ✅ |  |
