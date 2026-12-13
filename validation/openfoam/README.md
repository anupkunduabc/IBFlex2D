# OpenFOAM reference for the Schäfer–Turek 2D-2 cylinder (independent cross-check)

These files are the body-fitted reference solutions used in the paper (OpenFOAM v12, `incompressibleFluid`, second-order `backward` time scheme and `linearUpwind` convection, maximum Courant number 0.5).

```
python make_case.py st_m 1.0      # scale: 0.67 (coarse), 1.0 (medium), 1.5 (fine)
cd st_m && ./Allrun                # needs OpenFOAM v12
python ../of_stats.py st_m        # Cd_max, Cl_max, St, delta-p over t = 4.5-5.5 s
```

`result_st_*.json` hold the values reported in the paper. The statistics window is t = 4.5–5.5 s. The fine run was stopped at t = 5.5 s. On the coarse and medium meshes, t = 5–8 s gives the same values to within 0.15 %.
