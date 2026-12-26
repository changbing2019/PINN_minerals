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
| E2-2D | 20 | 12 | **FAIL** |

## E2-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.016 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | 0.256 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.431 | <= 0.1 | ❌ | t50 CORE2D 11.5 d, PINN 6.5 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.0164 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 0.752 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.457 | <= 0.1 | ❌ | t50 CORE2D 23.8 d, PINN 12.9 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.016 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 0.871 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.318 | <= 0.1 | ❌ | t50 CORE2D 43.0 d, PINN 29.3 d |
| node NRMSE | B-2 | node 211 (x=2, y=0) | 0.0346 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 211 (x=2, y=0) | 0.397 | >= 0.95 | ❌ |  |
| t50 relative error | B-2 | node 211 (x=2, y=0) | 0.388 | <= 0.1 | ❌ | t50 CORE2D 9.8 d, PINN 6.0 d |
| node NRMSE | B-2 | node 421 (x=4, y=0) | 0.0325 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 421 (x=4, y=0) | 0.809 | >= 0.95 | ❌ |  |
| t50 relative error | B-2 | node 421 (x=4, y=0) | 0.43 | <= 0.1 | ❌ | t50 CORE2D 19.5 d, PINN 11.1 d |
| node NRMSE | B-2 | node 741 (x=7, y=1) | 0.0308 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 741 (x=7, y=1) | 0.907 | >= 0.95 | ❌ |  |
| t50 relative error | B-2 | node 741 (x=7, y=1) | 0.299 | <= 0.1 | ❌ | t50 CORE2D 37.5 d, PINN 26.3 d |
| field NRMSE | A+ | all snapshots | 0.0298 | <= 0.05 | ✅ |  |
| field NRMSE | B-2 | all snapshots | 0.0343 | <= 0.05 | ✅ |  |
