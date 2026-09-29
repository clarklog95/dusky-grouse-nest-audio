# Dusky grouse nest vocal activity: Spawn Creek, 2024
# Run from this project folder: Rscript --vanilla nest_audio_analysis.R
# Install once if needed: install.packages(c("ggplot2", "lubridate", "suncalc"))
# Input is the unfiltered Kaleidoscope export; every row is one detection.
# No cluster filtering, call-type separation, or nest 10222 analysis is used.

if (dir.exists(".R-library")) .libPaths(c(".R-library", .libPaths()))
library(ggplot2)
library(lubridate)
library(suncalc)

# Study settings ---------------------------------------------------------------
tz <- "America/Denver"
nest_lat <- 41.7370  # Coordinates retained from the original analysis.
nest_lon <- -111.8338
# First exported recording begins at midnight May 29. Earlier deployment-day
# recordings are not represented. Assume continuous coverage through June 3 18:00
# as described in the manuscript; no recording-effort log was supplied.
recording_start <- ymd_hms("2024-05-29 00:00:00", tz = tz)
recording_end <- ymd_hms("2024-06-03 18:00:00", tz = tz)
# Retain the final saved marker, interpreted as first chick vocalization.
hatch_time <- ymd_hms("2024-06-02 22:00:00", tz = tz)
pre_start <- max(recording_start, hatch_time - days(5))
dir.create("outputs", showWarnings = FALSE)

# Import and hourly counts -----------------------------------------------------
calls <- read.csv("data/cluster.csv", check.names = FALSE)
stopifnot(all(c("DATE", "TIME", "TOP1MATCH*", "VOCALIZATIONS") %in% names(calls)))
stopifnot(all(!is.na(calls$VOCALIZATIONS) & calls$VOCALIZATIONS == 1))
# DATE/TIME are recorder-local clock values, not UTC values to be converted.
calls$datetime <- ymd_hms(paste(calls$DATE, calls$TIME), tz = tz)
stopifnot(!anyNA(calls$datetime), all(calls$datetime >= recording_start),
          all(calls$datetime < recording_end))
hourly <- data.frame(start = seq(recording_start, recording_end - hours(1), by = "hour"))
hourly$end <- hourly$start + hours(1)
hourly$midpoint <- hourly$start + minutes(30)
bin <- match(floor_date(calls$datetime, "hour"), hourly$start)
stopifnot(!anyNA(bin))
hourly$n <- tabulate(bin, nbins = nrow(hourly)) # Includes zero-detection hours.
stopifnot(sum(hourly$n) == nrow(calls))

# Sunrise, sunset, and day/night classification --------------------------------
sun <- getSunlightTimes(date = seq(as_date(recording_start, tz = tz),
                                 as_date(recording_end, tz = tz), by = "day"),
                        lat = nest_lat, lon = nest_lon,
                        keep = c("sunrise", "sunset"), tz = tz)
sun <- sun[order(sun$date), ]
i <- match(as_date(hourly$midpoint, tz = tz), sun$date)
hourly$period <- ifelse(hourly$midpoint >= sun$sunrise[i] &
                          hourly$midpoint < sun$sunset[i], "Day", "Night")
# Midpoint classification assigns each complete hour to exactly one period.
# This convention is newly explicit; it was not specified in the old script.
midnight <- ymd_hms(paste(sun$date, "00:00:00"), tz = tz)
night <- rbind(data.frame(start = midnight, end = sun$sunrise),
               data.frame(start = sun$sunset, end = midnight + days(1)))

# Figure 4: one count per clock hour, with night shading -------------------------
figure4 <- ggplot(hourly, aes(x = midpoint, y = n)) +
  geom_rect(data = night, aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "grey90") +
  geom_col(width = 3600, fill = "steelblue", colour = "black", linewidth = 0.15) +
  geom_vline(aes(xintercept = as.numeric(hatch_time),
                 linetype = "First chick vocalization"), colour = "firebrick") +
  scale_linetype_manual(values = c("First chick vocalization" = "dashed"), name = NULL) +
  scale_x_datetime(date_breaks = "1 day", date_labels = "%b %d", timezone = tz,
                   expand = c(0, 0)) +
  coord_cartesian(xlim = c(recording_start, recording_end)) +
  labs(x = "Date (MDT)", y = "Vocalizations per hour") +
  theme_classic(base_size = 12) + theme(legend.position = "top")

# Pre-hatch descriptive means and SEs ------------------------------------------
# Keep complete hours within the available portion of the five-day window.
pre <- hourly[hourly$start >= pre_start & hourly$end <= hatch_time, ]
day_night <- do.call(rbind, lapply(c("Day", "Night"), function(period) {
  x <- pre$n[pre$period == period]
  data.frame(period = period, hours = length(x), detections = sum(x),
             mean_per_hour = mean(x), se_per_hour = sd(x) / sqrt(length(x)))
}))
# These are descriptive means and conventional SEs across hours, not model
# predictions or estimates across independent nests. Only one nest was sampled.

# Figure 5: reconstruct the model described in the manuscript caption ----------
# Noon-to-noon coordinate: noon = 0, midnight = 12, following noon = 24.
# Use bin midpoints consistently for the model and the day/night classification.
pre$noon_hour <- (hour(pre$midpoint) + minute(pre$midpoint) / 60 - 12) %% 24
diel_model <- glm(n ~ noon_hour + I(noon_hour^2),
                  family = quasipoisson(link = "log"), data = pre)
prediction <- data.frame(noon_hour = seq(0, 24, length.out = 241))
fit <- predict(diel_model, newdata = prediction, type = "link", se.fit = TRUE)
# Pointwise 95% confidence intervals for the fitted mean on the link scale,
# transformed back to counts; these are not prediction intervals for new hours.
critical <- qt(0.975, df = df.residual(diel_model))
prediction$mean_per_hour <- exp(fit$fit)
prediction$se_link <- fit$se.fit
prediction$lower_95 <- exp(fit$fit - critical * fit$se.fit)
prediction$upper_95 <- exp(fit$fit + critical * fit$se.fit)
figure5 <- ggplot(prediction, aes(x = noon_hour, y = mean_per_hour)) +
  geom_ribbon(aes(ymin = lower_95, ymax = upper_95), fill = "steelblue", alpha = 0.25) +
  geom_line(colour = "steelblue4", linewidth = 0.9) +
  scale_x_continuous(breaks = seq(0, 24, 3),
                     labels = c("12:00", "15:00", "18:00", "21:00", "00:00",
                                "03:00", "06:00", "09:00", "12:00"),
                     expand = expansion(mult = 0.025)) +
  labs(x = "Time of day (MDT; noon to noon)", y = "Predicted vocalizations per hour") +
  theme_classic(base_size = 12)

# Save reproducible figures, counts, summaries, and model details ---------------
ggsave("outputs/figure4_hourly_counts.png", figure4, width = 9, height = 4.5, dpi = 300)
ggsave("outputs/figure4_hourly_counts.pdf", figure4, width = 9, height = 4.5)
ggsave("outputs/figure5_diel_model.png", figure5, width = 8, height = 4.5, dpi = 300)
ggsave("outputs/figure5_diel_model.pdf", figure5, width = 8, height = 4.5)
write.csv(hourly, "outputs/hourly_counts.csv", row.names = FALSE)
write.csv(pre, "outputs/pre_hatch_hourly_counts.csv", row.names = FALSE)
write.csv(day_night, "outputs/day_night_summary.csv", row.names = FALSE)
write.csv(prediction, "outputs/figure5_predictions.csv", row.names = FALSE)
capture.output(summary(diel_model), file = "outputs/figure5_model_summary.txt")
capture.output(sessionInfo(), file = "outputs/session_info.txt")
print(day_night, row.names = FALSE)
cat("Pre-hatch hours:", nrow(pre), "\nTotal detections:", nrow(calls), "\n")
