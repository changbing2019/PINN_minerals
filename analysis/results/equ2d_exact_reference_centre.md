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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00218 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.0111 | <= 0.1 | ✅ | t50 CORE2D 3.5 d, PINN 3.5 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.000438 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.00112 | <= 0.1 | ✅ | t50 CORE2D 15.7 d, PINN 15.7 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.000155 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.00149 | <= 0.1 | ✅ | t50 CORE2D 35.6 d, PINN 35.5 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00194 | <= 0.05 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.0103 | <= 0.1 | ✅ | t50 CORE2D 5.1 d, PINN 5.0 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.000328 | <= 0.05 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.00186 | <= 0.1 | ✅ | t50 CORE2D 20.3 d, PINN 20.3 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.00011 | <= 0.05 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.000386 | <= 0.1 | ✅ | t50 CORE2D 41.9 d, PINN 41.9 d |
| node NRMSE | C | node 221 (x=2, y=2) | 0.00206 | <= 0.05 | ✅ |  |
| node NSE | C | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | C | node 221 (x=2, y=2) | 0.01 | <= 0.1 | ✅ | t50 CORE2D 4.0 d, PINN 4.0 d |
| node NRMSE | C | node 431 (x=4, y=2) | 0.000369 | <= 0.05 | ✅ |  |
| node NSE | C | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C | node 431 (x=4, y=2) | 0.00126 | <= 0.1 | ✅ | t50 CORE2D 17.2 d, PINN 17.2 d |
| node NRMSE | C | node 746 (x=7, y=2) | 9.71e-05 | <= 0.05 | ✅ |  |
| node NSE | C | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C | node 746 (x=7, y=2) | 0.0011 | <= 0.1 | ✅ | t50 CORE2D 37.7 d, PINN 37.7 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.00249 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 5.37e-05 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 1.08e-06 | <= 0.1 | ✅ |  |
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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00142 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.0064 | <= 0.1 | ✅ | t50 CORE2D 5.5 d, PINN 5.5 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.000327 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0011 | <= 0.1 | ✅ | t50 CORE2D 21.2 d, PINN 21.2 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.000244 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.00466 | <= 0.1 | ✅ | t50 CORE2D 43.3 d, PINN 43.0 d |
| node NRMSE | B-2 | node 221 (x=2, y=2) | 0.00216 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 221 (x=2, y=2) | 0.0109 | <= 0.1 | ✅ | t50 CORE2D 3.9 d, PINN 3.9 d |
| node NRMSE | B-2 | node 431 (x=4, y=2) | 0.000401 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 431 (x=4, y=2) | 0.0011 | <= 0.1 | ✅ | t50 CORE2D 16.9 d, PINN 16.9 d |
| node NRMSE | B-2 | node 746 (x=7, y=2) | 0.000124 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 746 (x=7, y=2) | 0.00155 | <= 0.1 | ✅ | t50 CORE2D 37.4 d, PINN 37.4 d |
| node NRMSE | C | node 221 (x=2, y=2) | 0.00206 | <= 0.05 | ✅ |  |
| node NSE | C | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | C | node 221 (x=2, y=2) | 0.01 | <= 0.1 | ✅ | t50 CORE2D 4.0 d, PINN 4.0 d |
| node NRMSE | C | node 431 (x=4, y=2) | 0.000369 | <= 0.05 | ✅ |  |
| node NSE | C | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C | node 431 (x=4, y=2) | 0.00126 | <= 0.1 | ✅ | t50 CORE2D 17.2 d, PINN 17.2 d |
| node NRMSE | C | node 746 (x=7, y=2) | 9.71e-05 | <= 0.05 | ✅ |  |
| node NSE | C | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C | node 746 (x=7, y=2) | 0.0011 | <= 0.1 | ✅ | t50 CORE2D 37.7 d, PINN 37.7 d |
| node NRMSE | A2B | node 221 (x=2, y=2) | 0.00158 | <= 0.1 | ✅ |  |
| node NRMSE | A2B | node 431 (x=4, y=2) | 1.96e-05 | <= 0.1 | ✅ |  |
| node NRMSE | A2B | node 746 (x=7, y=2) | 3.46e-07 | <= 0.1 | ✅ |  |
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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00195 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.00825 | <= 0.1 | ✅ | t50 CORE2D 5.0 d, PINN 5.0 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.000332 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.00162 | <= 0.1 | ✅ | t50 CORE2D 20.2 d, PINN 20.2 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.000123 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.000771 | <= 0.1 | ✅ | t50 CORE2D 41.8 d, PINN 41.8 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.0022 | <= 0.05 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.0114 | <= 0.1 | ✅ | t50 CORE2D 3.5 d, PINN 3.4 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.000439 | <= 0.05 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.00242 | <= 0.1 | ✅ | t50 CORE2D 15.6 d, PINN 15.5 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.000158 | <= 0.05 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.00108 | <= 0.1 | ✅ | t50 CORE2D 35.4 d, PINN 35.4 d |
| node NRMSE | C+ | node 221 (x=2, y=2) | 0.00195 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 221 (x=2, y=2) | 0.00825 | <= 0.1 | ✅ | t50 CORE2D 5.1 d, PINN 5.0 d |
| node NRMSE | C+ | node 431 (x=4, y=2) | 0.000332 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 431 (x=4, y=2) | 0.00162 | <= 0.1 | ✅ | t50 CORE2D 20.3 d, PINN 20.2 d |
| node NRMSE | C+ | node 746 (x=7, y=2) | 0.000123 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 746 (x=7, y=2) | 0.000771 | <= 0.1 | ✅ | t50 CORE2D 41.8 d, PINN 41.8 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.00286 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 6.74e-05 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 1.87e-06 | <= 0.1 | ✅ |  |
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
