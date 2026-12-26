# 2-D equilibrium PINN acceptance against CORE2D (solutes)

Criteria (fixed in `analysis/acceptance.py`):

- `node_nrmse`: {'solute': 0.05, 'mineral': 0.1}
- `node_nse`: {'solute': 0.95, 'mineral': 0.9}
- `field_nrmse`: {'solute': 0.05, 'mineral': 0.1}
- `integral_rel_err`: 0.1
- `t50_rel_err`: 0.1
- `sign_agreement`: 1.0
- thresholds relaxed to 3× the CORE2D discretization error where that is larger
- PINN field RMSE ≤ 1/3 of the kinetic-vs-equilibrium signal

## Summary

| case | checks | failed | verdict |
|---|---|---|---|
| E2-2D | 20 | 13 | **FAIL** |

## E2-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.0213 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | -0.317 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.245 | <= 0.1 | ❌ | t50 CORE2D 11.5 d, PINN 8.7 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.0294 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 0.203 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.292 | <= 0.1 | ❌ | t50 CORE2D 23.8 d, PINN 16.8 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.0241 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 0.707 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.272 | <= 0.1 | ❌ | t50 CORE2D 43.0 d, PINN 31.3 d |
| node NRMSE | B-2 | node 211 (x=2, y=0) | 0.0467 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 211 (x=2, y=0) | -0.0952 | >= 0.95 | ❌ |  |
| t50 relative error | B-2 | node 211 (x=2, y=0) | 0.197 | <= 0.1 | ❌ | t50 CORE2D 9.8 d, PINN 7.8 d |
| node NRMSE | B-2 | node 421 (x=4, y=0) | 0.0581 | <= 0.05 | ❌ |  |
| node NSE | B-2 | node 421 (x=4, y=0) | 0.388 | >= 0.95 | ❌ |  |
| t50 relative error | B-2 | node 421 (x=4, y=0) | 0.238 | <= 0.1 | ❌ | t50 CORE2D 19.5 d, PINN 14.9 d |
| node NRMSE | B-2 | node 741 (x=7, y=1) | 0.046 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 741 (x=7, y=1) | 0.792 | >= 0.95 | ❌ |  |
| t50 relative error | B-2 | node 741 (x=7, y=1) | 0.246 | <= 0.1 | ❌ | t50 CORE2D 37.5 d, PINN 28.3 d |
| field NRMSE | A+ | all snapshots | 0.0392 | <= 0.05 | ✅ |  |
| field NRMSE | B-2 | all snapshots | 0.0481 | <= 0.05 | ✅ |  |
