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
| E1-2D | 26 | 4 | **FAIL** |
| E2-2D | 26 | 4 | **FAIL** |
| E3-2D | 36 | 6 | **FAIL** |

## E1-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.0127 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.954 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.217 | <= 0.1 | ❌ | t50 CORE2D 3.5 d, PINN 4.3 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.00874 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.99 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0121 | <= 0.1 | ✅ | t50 CORE2D 15.7 d, PINN 15.9 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0175 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.978 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.0313 | <= 0.1 | ✅ | t50 CORE2D 35.6 d, PINN 34.5 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.0102 | <= 0.05 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.94 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.143 | <= 0.1 | ❌ | t50 CORE2D 5.1 d, PINN 5.8 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.00641 | <= 0.05 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.986 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.000335 | <= 0.1 | ✅ | t50 CORE2D 20.3 d, PINN 20.3 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0125 | <= 0.05 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.967 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.0333 | <= 0.1 | ✅ | t50 CORE2D 41.9 d, PINN 40.5 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.00325 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 4.37e-05 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 2.77e-05 | <= 0.1 | ✅ |  |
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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00733 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.934 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.13 | <= 0.1 | ❌ | t50 CORE2D 5.5 d, PINN 6.3 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.00443 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.984 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.000859 | <= 0.1 | ✅ | t50 CORE2D 21.2 d, PINN 21.2 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.00851 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.964 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.0399 | <= 0.1 | ✅ | t50 CORE2D 43.3 d, PINN 41.5 d |
| node NRMSE | B-2 | node 221 (x=2, y=2) | 0.012 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 221 (x=2, y=2) | 0.95 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 221 (x=2, y=2) | 0.192 | <= 0.1 | ❌ | t50 CORE2D 3.9 d, PINN 4.7 d |
| node NRMSE | B-2 | node 431 (x=4, y=2) | 0.00806 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 431 (x=4, y=2) | 0.989 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 431 (x=4, y=2) | 0.00792 | <= 0.1 | ✅ | t50 CORE2D 16.9 d, PINN 17.1 d |
| node NRMSE | B-2 | node 746 (x=7, y=2) | 0.016 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 746 (x=7, y=2) | 0.975 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 746 (x=7, y=2) | 0.0334 | <= 0.1 | ✅ | t50 CORE2D 37.4 d, PINN 36.2 d |
| node NRMSE | A2B | node 221 (x=2, y=2) | 0.00195 | <= 0.1 | ✅ |  |
| node NRMSE | A2B | node 431 (x=4, y=2) | 1.6e-05 | <= 0.1 | ✅ |  |
| node NRMSE | A2B | node 746 (x=7, y=2) | 8.5e-06 | <= 0.1 | ✅ |  |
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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.0103 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.941 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.148 | <= 0.1 | ❌ | t50 CORE2D 5.0 d, PINN 5.8 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.00649 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.986 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.000733 | <= 0.1 | ✅ | t50 CORE2D 20.2 d, PINN 20.3 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0127 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.967 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.0343 | <= 0.1 | ✅ | t50 CORE2D 41.8 d, PINN 40.4 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.0127 | <= 0.05 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.955 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.218 | <= 0.1 | ❌ | t50 CORE2D 3.5 d, PINN 4.2 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.00877 | <= 0.05 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.99 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.0113 | <= 0.1 | ✅ | t50 CORE2D 15.6 d, PINN 15.8 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0175 | <= 0.05 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.979 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.0308 | <= 0.1 | ✅ | t50 CORE2D 35.4 d, PINN 34.3 d |
| node NRMSE | C+ | node 221 (x=2, y=2) | 0.0103 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 221 (x=2, y=2) | 0.941 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 221 (x=2, y=2) | 0.148 | <= 0.1 | ❌ | t50 CORE2D 5.1 d, PINN 5.8 d |
| node NRMSE | C+ | node 431 (x=4, y=2) | 0.00649 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 431 (x=4, y=2) | 0.986 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 431 (x=4, y=2) | 0.000733 | <= 0.1 | ✅ | t50 CORE2D 20.3 d, PINN 20.3 d |
| node NRMSE | C+ | node 746 (x=7, y=2) | 0.0127 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 746 (x=7, y=2) | 0.967 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 746 (x=7, y=2) | 0.0343 | <= 0.1 | ✅ | t50 CORE2D 41.8 d, PINN 40.4 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.00368 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 5.76e-05 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 2.96e-05 | <= 0.1 | ✅ |  |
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
