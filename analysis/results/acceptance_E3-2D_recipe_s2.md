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
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.0248 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | 0.288 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.419 | <= 0.1 | ❌ | t50 CORE2D 11.1 d, PINN 6.5 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.0248 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 0.768 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.448 | <= 0.1 | ❌ | t50 CORE2D 22.8 d, PINN 12.6 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.0239 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 0.882 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.315 | <= 0.1 | ❌ | t50 CORE2D 42.0 d, PINN 28.8 d |
| node NRMSE | B- | node 211 (x=2, y=0) | 0.0402 | <= 0.05 | ✅ |  |
| node NSE | B- | node 211 (x=2, y=0) | 0.446 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 211 (x=2, y=0) | 0.374 | <= 0.1 | ❌ | t50 CORE2D 9.2 d, PINN 5.8 d |
| node NRMSE | B- | node 421 (x=4, y=0) | 0.0365 | <= 0.05 | ✅ |  |
| node NSE | B- | node 421 (x=4, y=0) | 0.827 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 421 (x=4, y=0) | 0.422 | <= 0.1 | ❌ | t50 CORE2D 18.2 d, PINN 10.5 d |
| node NRMSE | B- | node 741 (x=7, y=1) | 0.0342 | <= 0.05 | ✅ |  |
| node NSE | B- | node 741 (x=7, y=1) | 0.918 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 741 (x=7, y=1) | 0.291 | <= 0.1 | ❌ | t50 CORE2D 35.6 d, PINN 25.2 d |
| node NRMSE | C+ | node 211 (x=2, y=0) | 0.0248 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 211 (x=2, y=0) | 0.288 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 211 (x=2, y=0) | 0.419 | <= 0.1 | ❌ | t50 CORE2D 11.1 d, PINN 6.5 d |
| node NRMSE | C+ | node 421 (x=4, y=0) | 0.0248 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 421 (x=4, y=0) | 0.768 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 421 (x=4, y=0) | 0.448 | <= 0.1 | ❌ | t50 CORE2D 22.8 d, PINN 12.6 d |
| node NRMSE | C+ | node 741 (x=7, y=1) | 0.0239 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 741 (x=7, y=1) | 0.882 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 741 (x=7, y=1) | 0.315 | <= 0.1 | ❌ | t50 CORE2D 42.0 d, PINN 28.8 d |
| field NRMSE | A+ | all snapshots | 0.0302 | <= 0.05 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0376 | <= 0.05 | ✅ |  |
| field NRMSE | C+ | all snapshots | 0.0302 | <= 0.05 | ✅ |  |
