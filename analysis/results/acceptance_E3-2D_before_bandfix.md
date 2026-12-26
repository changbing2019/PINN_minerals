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
| E3-2D | 30 | 16 | **FAIL** |

## E3-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.0222 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | 0.428 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.257 | <= 0.1 | ❌ | t50 CORE2D 11.1 d, PINN 8.3 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.0225 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 0.808 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.16 | <= 0.1 | ❌ | t50 CORE2D 22.8 d, PINN 19.1 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.0323 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 0.784 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.0313 | <= 0.1 | ✅ | t50 CORE2D 42.0 d, PINN 40.7 d |
| node NRMSE | B- | node 211 (x=2, y=0) | 0.0349 | <= 0.05 | ✅ |  |
| node NSE | B- | node 211 (x=2, y=0) | 0.582 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 211 (x=2, y=0) | 0.338 | <= 0.1 | ❌ | t50 CORE2D 9.2 d, PINN 6.1 d |
| node NRMSE | B- | node 421 (x=4, y=0) | 0.0319 | <= 0.05 | ✅ |  |
| node NSE | B- | node 421 (x=4, y=0) | 0.868 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 421 (x=4, y=0) | 0.201 | <= 0.1 | ❌ | t50 CORE2D 18.2 d, PINN 14.5 d |
| node NRMSE | B- | node 741 (x=7, y=1) | 0.0438 | <= 0.05 | ✅ |  |
| node NSE | B- | node 741 (x=7, y=1) | 0.866 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 741 (x=7, y=1) | 0.00666 | <= 0.1 | ✅ | t50 CORE2D 35.6 d, PINN 35.3 d |
| node NRMSE | C+ | node 211 (x=2, y=0) | 0.0222 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 211 (x=2, y=0) | 0.428 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 211 (x=2, y=0) | 0.257 | <= 0.1 | ❌ | t50 CORE2D 11.1 d, PINN 8.3 d |
| node NRMSE | C+ | node 421 (x=4, y=0) | 0.0225 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 421 (x=4, y=0) | 0.808 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 421 (x=4, y=0) | 0.16 | <= 0.1 | ❌ | t50 CORE2D 22.8 d, PINN 19.1 d |
| node NRMSE | C+ | node 741 (x=7, y=1) | 0.0323 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 741 (x=7, y=1) | 0.784 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 741 (x=7, y=1) | 0.0313 | <= 0.1 | ✅ | t50 CORE2D 42.0 d, PINN 40.7 d |
| field NRMSE | A+ | all snapshots | 0.0419 | <= 0.05 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.055 | <= 0.05 | ❌ |  |
| field NRMSE | C+ | all snapshots | 0.0419 | <= 0.05 | ✅ |  |
