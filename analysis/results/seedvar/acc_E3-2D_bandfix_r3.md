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
| E3-2D | 30 | 22 | **FAIL** |

## E3-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.0331 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | -0.271 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.23 | <= 0.1 | ❌ | t50 CORE2D 11.1 d, PINN 8.6 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.0446 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 0.25 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.275 | <= 0.1 | ❌ | t50 CORE2D 22.8 d, PINN 16.5 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.0361 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 0.731 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.267 | <= 0.1 | ❌ | t50 CORE2D 42.0 d, PINN 30.8 d |
| node NRMSE | B- | node 211 (x=2, y=0) | 0.0544 | <= 0.05 | ❌ |  |
| node NSE | B- | node 211 (x=2, y=0) | -0.014 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 211 (x=2, y=0) | 0.183 | <= 0.1 | ❌ | t50 CORE2D 9.2 d, PINN 7.5 d |
| node NRMSE | B- | node 421 (x=4, y=0) | 0.065 | <= 0.05 | ❌ |  |
| node NSE | B- | node 421 (x=4, y=0) | 0.454 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 421 (x=4, y=0) | 0.219 | <= 0.1 | ❌ | t50 CORE2D 18.2 d, PINN 14.2 d |
| node NRMSE | B- | node 741 (x=7, y=1) | 0.0507 | <= 0.05 | ❌ |  |
| node NSE | B- | node 741 (x=7, y=1) | 0.821 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 741 (x=7, y=1) | 0.235 | <= 0.1 | ❌ | t50 CORE2D 35.6 d, PINN 27.2 d |
| node NRMSE | C+ | node 211 (x=2, y=0) | 0.0331 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 211 (x=2, y=0) | -0.271 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 211 (x=2, y=0) | 0.23 | <= 0.1 | ❌ | t50 CORE2D 11.1 d, PINN 8.6 d |
| node NRMSE | C+ | node 421 (x=4, y=0) | 0.0446 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 421 (x=4, y=0) | 0.25 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 421 (x=4, y=0) | 0.275 | <= 0.1 | ❌ | t50 CORE2D 22.8 d, PINN 16.5 d |
| node NRMSE | C+ | node 741 (x=7, y=1) | 0.0361 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 741 (x=7, y=1) | 0.731 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 741 (x=7, y=1) | 0.267 | <= 0.1 | ❌ | t50 CORE2D 42.0 d, PINN 30.8 d |
| field NRMSE | A+ | all snapshots | 0.0419 | <= 0.05 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0522 | <= 0.05 | ❌ |  |
| field NRMSE | C+ | all snapshots | 0.0419 | <= 0.05 | ✅ |  |
