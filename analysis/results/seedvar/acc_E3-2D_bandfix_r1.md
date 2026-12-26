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
| E3-2D | 30 | 21 | **FAIL** |

## E3-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.0267 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | 0.172 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.265 | <= 0.1 | ❌ | t50 CORE2D 11.1 d, PINN 8.2 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.0356 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 0.52 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.347 | <= 0.1 | ❌ | t50 CORE2D 22.8 d, PINN 14.8 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.0367 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 0.722 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.197 | <= 0.1 | ❌ | t50 CORE2D 42.0 d, PINN 33.7 d |
| node NRMSE | B- | node 211 (x=2, y=0) | 0.0434 | <= 0.05 | ✅ |  |
| node NSE | B- | node 211 (x=2, y=0) | 0.355 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 211 (x=2, y=0) | 0.215 | <= 0.1 | ❌ | t50 CORE2D 9.2 d, PINN 7.2 d |
| node NRMSE | B- | node 421 (x=4, y=0) | 0.0513 | <= 0.05 | ❌ |  |
| node NSE | B- | node 421 (x=4, y=0) | 0.66 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 421 (x=4, y=0) | 0.302 | <= 0.1 | ❌ | t50 CORE2D 18.2 d, PINN 12.7 d |
| node NRMSE | B- | node 741 (x=7, y=1) | 0.052 | <= 0.05 | ❌ |  |
| node NSE | B- | node 741 (x=7, y=1) | 0.811 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 741 (x=7, y=1) | 0.196 | <= 0.1 | ❌ | t50 CORE2D 35.6 d, PINN 28.6 d |
| node NRMSE | C+ | node 211 (x=2, y=0) | 0.0267 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 211 (x=2, y=0) | 0.172 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 211 (x=2, y=0) | 0.265 | <= 0.1 | ❌ | t50 CORE2D 11.1 d, PINN 8.2 d |
| node NRMSE | C+ | node 421 (x=4, y=0) | 0.0356 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 421 (x=4, y=0) | 0.52 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 421 (x=4, y=0) | 0.347 | <= 0.1 | ❌ | t50 CORE2D 22.8 d, PINN 14.8 d |
| node NRMSE | C+ | node 741 (x=7, y=1) | 0.0367 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 741 (x=7, y=1) | 0.722 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 741 (x=7, y=1) | 0.197 | <= 0.1 | ❌ | t50 CORE2D 42.0 d, PINN 33.7 d |
| field NRMSE | A+ | all snapshots | 0.0406 | <= 0.05 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0505 | <= 0.05 | ❌ |  |
| field NRMSE | C+ | all snapshots | 0.0406 | <= 0.05 | ✅ |  |
