# 2-D equilibrium PINN acceptance against CORE2D, with the De Simoni mineral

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
| E1-2D | 26 | 1 | **FAIL** |
| E2-2D | 26 | 1 | **FAIL** |
| E3-2D | 36 | 1 | **FAIL** |

## E1-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.0039 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | 0.995 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.0275 | <= 0.1 | ✅ | t50 CORE2D 9.3 d, PINN 9.0 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.00618 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 0.995 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.00144 | <= 0.1 | ✅ | t50 CORE2D 18.3 d, PINN 18.3 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.0164 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 0.981 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.00797 | <= 0.1 | ✅ | t50 CORE2D 35.7 d, PINN 35.4 d |
| node NRMSE | B- | node 211 (x=2, y=0) | 0.00238 | <= 0.05 | ✅ |  |
| node NSE | B- | node 211 (x=2, y=0) | 0.993 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 211 (x=2, y=0) | 0.0391 | <= 0.1 | ✅ | t50 CORE2D 11.1 d, PINN 10.7 d |
| node NRMSE | B- | node 421 (x=4, y=0) | 0.00432 | <= 0.05 | ✅ |  |
| node NSE | B- | node 421 (x=4, y=0) | 0.993 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 421 (x=4, y=0) | 0.00163 | <= 0.1 | ✅ | t50 CORE2D 22.8 d, PINN 22.7 d |
| node NRMSE | B- | node 741 (x=7, y=1) | 0.0116 | <= 0.05 | ✅ |  |
| node NSE | B- | node 741 (x=7, y=1) | 0.972 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 741 (x=7, y=1) | 0.0119 | <= 0.1 | ✅ | t50 CORE2D 42.1 d, PINN 41.6 d |
| node NRMSE | AB | node 211 (x=2, y=0) | 0.00103 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 421 (x=4, y=0) | 5.17e-05 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 741 (x=7, y=1) | 3.02e-05 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.0205 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0204 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.0168 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0167 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.0189 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0188 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.0188 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.149 | <= 0.1 | ❌ | ∫ΔM CORE2D 26.73, PINN 22.74 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.0737 |  | info | ∫ΔM CORE2D 30.7, PINN 28.44 |
| ΔM sign agreement | AB | 3192 significant points | 1 | >= 1 | ✅ |  |

## E2-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.00153 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | 0.993 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.0488 | <= 0.1 | ✅ | t50 CORE2D 11.5 d, PINN 10.9 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.00295 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 0.992 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.0102 | <= 0.1 | ✅ | t50 CORE2D 23.8 d, PINN 23.5 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.00784 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 0.969 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.00753 | <= 0.1 | ✅ | t50 CORE2D 43.0 d, PINN 42.7 d |
| node NRMSE | B-2 | node 211 (x=2, y=0) | 0.00339 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 211 (x=2, y=0) | 0.994 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 211 (x=2, y=0) | 0.03 | <= 0.1 | ✅ | t50 CORE2D 9.8 d, PINN 9.5 d |
| node NRMSE | B-2 | node 421 (x=4, y=0) | 0.0056 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 421 (x=4, y=0) | 0.994 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 421 (x=4, y=0) | 0.00304 | <= 0.1 | ✅ | t50 CORE2D 19.5 d, PINN 19.5 d |
| node NRMSE | B-2 | node 741 (x=7, y=1) | 0.0149 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 741 (x=7, y=1) | 0.978 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 741 (x=7, y=1) | 0.00902 | <= 0.1 | ✅ | t50 CORE2D 37.5 d, PINN 37.2 d |
| node NRMSE | A2B | node 211 (x=2, y=0) | 0.000279 | <= 0.1 | ✅ |  |
| node NRMSE | A2B | node 421 (x=4, y=0) | 1.74e-05 | <= 0.1 | ✅ |  |
| node NRMSE | A2B | node 741 (x=7, y=1) | 8.64e-06 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.0177 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0175 |  | info |  |
| field NRMSE | B-2 | snapshots t > 0 | 0.0189 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | B-2 | all snapshots | 0.0188 |  | info |  |
| field NRMSE | A2B | snapshots t > 0, without the 21 inflow nodes | 0.0159 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | A2B | snapshots t > 0 | 0.0157 |  | info |  |
| field NRMSE (with t = 0, info) | A2B | all snapshots, without inflow nodes | 0.0157 |  | info |  |
| ∫ΔM relative error | A2B | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.222 | <= 0.1 | ❌ | ∫ΔM CORE2D 11.44, PINN 8.892 |
| ∫ΔM relative error (all nodes, info) | A2B | t = 300 d | 0.131 |  | info | ∫ΔM CORE2D 13.63, PINN 11.84 |
| ΔM sign agreement | A2B | 2236 significant points | 1 | >= 1 | ✅ |  |

## E3-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.00242 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | 0.993 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.0397 | <= 0.1 | ✅ | t50 CORE2D 11.1 d, PINN 10.7 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.00437 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 0.993 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.00475 | <= 0.1 | ✅ | t50 CORE2D 22.8 d, PINN 22.6 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.0117 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 0.972 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.0112 | <= 0.1 | ✅ | t50 CORE2D 42.0 d, PINN 41.5 d |
| node NRMSE | B- | node 211 (x=2, y=0) | 0.00394 | <= 0.05 | ✅ |  |
| node NSE | B- | node 211 (x=2, y=0) | 0.995 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 211 (x=2, y=0) | 0.0276 | <= 0.1 | ✅ | t50 CORE2D 9.2 d, PINN 9.0 d |
| node NRMSE | B- | node 421 (x=4, y=0) | 0.0062 | <= 0.05 | ✅ |  |
| node NSE | B- | node 421 (x=4, y=0) | 0.995 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 421 (x=4, y=0) | 0.00114 | <= 0.1 | ✅ | t50 CORE2D 18.2 d, PINN 18.2 d |
| node NRMSE | B- | node 741 (x=7, y=1) | 0.0165 | <= 0.05 | ✅ |  |
| node NSE | B- | node 741 (x=7, y=1) | 0.981 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 741 (x=7, y=1) | 0.00867 | <= 0.1 | ✅ | t50 CORE2D 35.6 d, PINN 35.2 d |
| node NRMSE | C+ | node 211 (x=2, y=0) | 0.00242 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 211 (x=2, y=0) | 0.993 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 211 (x=2, y=0) | 0.0397 | <= 0.1 | ✅ | t50 CORE2D 11.1 d, PINN 10.7 d |
| node NRMSE | C+ | node 421 (x=4, y=0) | 0.00437 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 421 (x=4, y=0) | 0.993 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 421 (x=4, y=0) | 0.00475 | <= 0.1 | ✅ | t50 CORE2D 22.8 d, PINN 22.6 d |
| node NRMSE | C+ | node 741 (x=7, y=1) | 0.0117 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 741 (x=7, y=1) | 0.972 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 741 (x=7, y=1) | 0.0112 | <= 0.1 | ✅ | t50 CORE2D 42.0 d, PINN 41.5 d |
| node NRMSE | AB | node 211 (x=2, y=0) | 0.00119 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 421 (x=4, y=0) | 5.84e-05 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 741 (x=7, y=1) | 3.26e-05 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.0169 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0167 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.0206 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0205 |  | info |  |
| field NRMSE | C+ | snapshots t > 0 | 0.0169 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | C+ | all snapshots | 0.0167 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.0213 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0211 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.0211 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.142 | <= 0.1 | ❌ | ∫ΔM CORE2D 25.37, PINN 21.77 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.0636 |  | info | ∫ΔM CORE2D 29.03, PINN 27.18 |
| ΔM sign agreement | AB | 3329 significant points | 1 | >= 1 | ✅ |  |
