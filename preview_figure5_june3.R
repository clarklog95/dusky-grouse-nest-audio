# Run from the project root after nest_audio_analysis.R.
# Manuscript Figure 5: hourly overview and 15-minute detail around the first
# detected chick call. The timeline uses the same detections as the analysis.
if (dir.exists(".R-library")) .libPaths(c(".R-library", .libPaths()))
library(ggplot2)
library(lubridate)
library(suncalc)

tz <- "America/Denver"
hourly <- read.csv("outputs/hourly_counts.csv")
hourly$midpoint <- ymd_hms(hourly$midpoint, tz = tz)
first_call <- ymd_hm("2024-06-02 22:00", tz = tz)
june3 <- ymd("2024-06-03", tz = tz)
detail_start <- first_call - hours(1)
recording_start <- min(hourly$midpoint) - minutes(30)
recording_end <- max(hourly$midpoint) + minutes(30)
calls <- read.csv("data/cluster.csv")
call_time <- ymd_hms(paste(calls$DATE, calls$TIME), tz = tz)
intervals <- seq(detail_start, recording_end, by = "15 min")
quarter_hour <- data.frame(
  midpoint = head(intervals, -1) + seconds(450),
  n = tabulate(
    findInterval(call_time[call_time >= detail_start & call_time < recording_end], intervals),
    nbins = length(intervals) - 1L
  )
)
detail_ticks <- c(detail_start, seq(june3, recording_end, by = "3 hours"))
stopifnot(!anyNA(call_time), sum(hourly$n) == nrow(calls),
          sum(quarter_hour$n) == sum(hourly$n[hourly$midpoint >= detail_start]))

sun <- getSunlightTimes(
  date = seq(as_date(recording_start, tz = tz), as_date(recording_end, tz = tz), by = "day"),
  lat = 41.7370, lon = -111.8338, keep = c("sunrise", "sunset"), tz = tz
)
midnight <- ymd(sun$date, tz = tz)
night <- rbind(
  data.frame(start = midnight, end = sun$sunrise),
  data.frame(start = sun$sunset, end = midnight + days(1))
)
day <- data.frame(start = sun$sunrise, end = sun$sunset)

make_panel <- function(data, time_limits, breaks, labels, title, axis_title,
                       bin_width, y_title, y_max, y_step) {
  ggplot(data, aes(midpoint, n)) +
    geom_rect(data = day, aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = "#FFF7D9") +
    geom_rect(data = night, aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = "#EEEEEE") +
    geom_col(width = bin_width, fill = "#5384AD", colour = "#25394A", linewidth = 0.18) +
    geom_vline(xintercept = as.numeric(first_call), colour = "#B22222", linetype = "dashed") +
    scale_x_datetime(breaks = breaks, date_labels = labels, timezone = tz,
                     expand = expansion(mult = 0)) +
    scale_y_continuous(breaks = seq(0, y_max, y_step), expand = expansion(mult = 0)) +
    coord_cartesian(xlim = time_limits, ylim = c(0, y_max)) +
    labs(title = title, x = axis_title, y = y_title) +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(face = "bold"),
          plot.margin = margin(6, 16, 6, 6),
          panel.grid.major.y = element_line(colour = "#D2D6DA", linewidth = 0.25))
}

overview <- make_panel(
  hourly, c(recording_start, recording_end),
  seq(recording_start, recording_end, by = "day"), "%b %d",
  "(a) Overview", "Date (MDT)", 3600, "Hen vocalizations per hour", 1000, 250
) +
  annotate("text", x = first_call - minutes(78), y = 920, hjust = 1,
           label = "First detected chick call", colour = "#B22222", size = 3.2)

detail <- make_panel(
  quarter_hour, c(detail_start, recording_end), detail_ticks, "%H:%M",
  "(b) Late June 2 and June 3", "Local time (MDT)",
  900, "Hen vocalizations per 15 min", 400, 100
) +
  annotate("text", x = first_call + minutes(12), y = 370, hjust = 0,
           label = "First detected chick call", colour = "#B22222", size = 3.2)

overview_grob <- ggplotGrob(overview)
detail_grob <- ggplotGrob(detail)
common_widths <- grid::unit.pmax(overview_grob$widths, detail_grob$widths)
overview_grob$widths <- common_widths
detail_grob$widths <- common_widths
overview_panel_row <- overview_grob$layout$t[overview_grob$layout$name == "panel"]
overview_grob$heights[overview_panel_row] <- grid::unit(1.3, "null")
figure <- rbind(overview_grob, detail_grob, size = "first")
ggsave("outputs/figure5_june3_taller_preview.png", figure, width = 7, height = 7, dpi = 300, bg = "white")
ggsave("outputs/figure5_june3_taller_preview.pdf", figure, width = 7, height = 7, bg = "white")
