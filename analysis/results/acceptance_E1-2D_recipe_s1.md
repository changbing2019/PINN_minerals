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
| E1-2D | 20 | 12 | **FAIL** |

## E1-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.0436 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | 0.334 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.585 | <= 0.1 | ❌ | t50 CORE2D 9.3 d, PINN 3.8 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.047 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 0.708 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.565 | <= 0.1 | ❌ | t50 CORE2D 18.3 d, PINN 8.0 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.0353 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 0.911 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.381 | <= 0.1 | ❌ | t50 CORE2D 35.7 d, PINN 22.1 d |
| node NRMSE | B- | node 211 (x=2, y=0) | 0.026 | <= 0.05 | ✅ |  |
| node NSE | B- | node 211 (x=2, y=0) | 0.187 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 211 (x=2, y=0) | 0.614 | <= 0.1 | ❌ | t50 CORE2D 11.1 d, PINN 4.3 d |
| node NRMSE | B- | node 421 (x=4, y=0) | 0.0298 | <= 0.05 | ✅ |  |
| node NSE | B- | node 421 (x=4, y=0) | 0.654 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 421 (x=4, y=0) | 0.575 | <= 0.1 | ❌ | t50 CORE2D 22.8 d, PINN 9.7 d |
| node NRMSE | B- | node 741 (x=7, y=1) | 0.0219 | <= 0.05 | ✅ |  |
| node NSE | B- | node 741 (x=7, y=1) | 0.897 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 741 (x=7, y=1) | 0.397 | <= 0.1 | ❌ | t50 CORE2D 42.1 d, PINN 25.4 d |
| field NRMSE | A+ | all snapshots | 0.0391 | <= 0.05 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0308 | <= 0.05 | ✅ |  |
