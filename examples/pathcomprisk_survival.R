# Run pathcomprisk_example.R first to prepare the data and models.
set.seed(2026)
fit_sp <- cmest_pathcomprisk(
  dreg = dreg, mreg = mreg, mvar = mvar, yreg = yreg,
  avar = "E", a = 1.434303, astar = 2.569418,
  data = dat, time_points = time_points,
  yreg_time = "time_to_event", yreg_event = "eventHappened", yreg_mvar = "M",
  estimate = "sp", t = 20, nboot = 20, ncores = 4
)
print(fit_sp)
