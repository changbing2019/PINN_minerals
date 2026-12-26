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
| E3-2D | 30 | 18 | **FAIL** |

## E3-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.0265 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | 0.189 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.614 | <= 0.1 | ❌ | t50 CORE2D 11.1 d, PINN 4.3 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.0302 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 0.655 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.576 | <= 0.1 | ❌ | t50 CORE2D 22.8 d, PINN 9.6 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.0223 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 0.898 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.396 | <= 0.1 | ❌ | t50 CORE2D 42.0 d, PINN 25.4 d |
| node NRMSE | B- | node 211 (x=2, y=0) | 0.044 | <= 0.05 | ✅ |  |
| node NSE | B- | node 211 (x=2, y=0) | 0.338 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 211 (x=2, y=0) | 0.584 | <= 0.1 | ❌ | t50 CORE2D 9.2 d, PINN 3.8 d |
| node NRMSE | B- | node 421 (x=4, y=0) | 0.0474 | <= 0.05 | ✅ |  |
| node NSE | B- | node 421 (x=4, y=0) | 0.709 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 421 (x=4, y=0) | 0.564 | <= 0.1 | ❌ | t50 CORE2D 18.2 d, PINN 7.9 d |
| node NRMSE | B- | node 741 (x=7, y=1) | 0.0356 | <= 0.05 | ✅ |  |
| node NSE | B- | node 741 (x=7, y=1) | 0.912 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 741 (x=7, y=1) | 0.381 | <= 0.1 | ❌ | t50 CORE2D 35.6 d, PINN 22.0 d |
| node NRMSE | C+ | node 211 (x=2, y=0) | 0.0265 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 211 (x=2, y=0) | 0.189 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 211 (x=2, y=0) | 0.614 | <= 0.1 | ❌ | t50 CORE2D 11.1 d, PINN 4.3 d |
| node NRMSE | C+ | node 421 (x=4, y=0) | 0.0302 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 421 (x=4, y=0) | 0.655 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 421 (x=4, y=0) | 0.576 | <= 0.1 | ❌ | t50 CORE2D 22.8 d, PINN 9.6 d |
| node NRMSE | C+ | node 741 (x=7, y=1) | 0.0223 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 741 (x=7, y=1) | 0.898 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 741 (x=7, y=1) | 0.396 | <= 0.1 | ❌ | t50 CORE2D 42.0 d, PINN 25.4 d |
| field NRMSE | A+ | all snapshots | 0.0309 | <= 0.05 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0394 | <= 0.05 | ✅ |  |
| field NRMSE | C+ | all snapshots | 0.0309 | <= 0.05 | ✅ |  |
