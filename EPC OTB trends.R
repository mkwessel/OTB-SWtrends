
#*******************************************************************************************;

# Project        :  OTB Regional Stormwater
#
# Program name   :  OTB Trends
#
# Date           :  12/24/25
#
# Description    :   Conducts seasonal mann kendall trend tests
#
# Input datasets :   Various
#
# Output datasets:   trends_full_join
#
# Programmer(s)  :   Mike Wessel
#
#
#*******************************************************************************************;
#
# History:
#
#
#*******************************************************************************************


# See library statements below for needed packages that need to be installed if not already
# e.g.  install.packages("rkt",dependencies=TRUE) # package to perform seasonal kendall tau;

# open libraries
library(tidyverse)
library(haven)
library(rkt)
library(here)
library(forecast)
library(pracma)
library(xts)
library(lmtest)
library(EnvStats)
library(imputeTS)
library(car)
library(foreign)
library(kableExtra)
library(tbeptools)
library(sf)
library(rlang)  # for %||%


### CLEAR WORKSPACE - EACH RUN REQUIRES CLEARING CACHE TO RESET LISTS ETC..
rm(list = ls())


path<-file.path("D:/ESAGithub2/OTB-SWtrends/data/RWMSpreadsheet_ThroughCurrentReportMonth.xlsx")

#list packages
ls("package:tbeptools")
#vignette for function
?tbeptools::epcdata


# alter the function since i cant seem to connect to sharepoint
read_rwm<-function (xlsx, download_latest = FALSE, na = c("", "NULL"))
{
  # urlin <- "https://epcbocc.sharepoint.com/:x:/s/Share/EYXZ5t16UlFGk1rzIU91VogBa8U37lh8z_Hftf2KJISSHg?e=8r1SUL&download=1"
  # read_dlcurrent(xlsx, download_latest, urlin = urlin)
  # if (!download_latest)
  #   stopifnot(file.exists(xlsx))
  out <- suppressWarnings(readxl::read_xlsx(path, sheet = "RWMDataSpreadsheet",
                                            col_types = c("numeric", "numeric", "text", "text", "text",
                                                          "text", "numeric", "numeric", "text", "numeric",
                                                          "numeric", "text", "date", "text", "numeric", "text",
                                                          "text", "numeric", "numeric", "numeric", "numeric",
                                                          "text", "text", "text", "numeric", "text", "numeric",
                                                          "text", "numeric", "text", "numeric", "text", "numeric",
                                                          "text", "numeric", "text", "numeric", "text", "numeric",
                                                          "text", "numeric", "text", "numeric", "text", "numeric",
                                                          "text", "numeric", "text", "numeric", "text", "numeric",
                                                          "text", "numeric", "text", "numeric", "text", "numeric",
                                                          "text", "numeric", "text", "numeric", "text", "numeric",
                                                          "text", "numeric", "text", "text", "text", "text",
                                                          "text", "text", "text", "text", "text", "text", "text",
                                                          "text", "text", "text", "text", "text", "text", "text",
                                                          "text", "text", "text", "text", "text", "text", "text",
                                                          "text", "text", "text", "text", "text", "text", "text",
                                                          "text", "text", "text", "text", "text", "text", "text",
                                                          "text", "text", "text", "text", "text", "text", "text",
                                                          "text", "text", "text", "text", "text", "text", "text",
                                                          "text", "text", "text", "text", "text", "text", "text",
                                                          "text", "text", "text", "text", "text", "text", "text",
                                                          "text", "text", "text", "text", "text", "text", "text",
                                                          "text", "text", "text", "text", "text", "text", "text",
                                                          "text", "text", "text", "text", "text", "text", "text",
                                                          "text", "text", "text", "text", "text", "text", "text",
                                                          "text", "text"), na = na))
  names(out) <- gsub("\\r\\n", "_", names(out))
  names(out) <- gsub("/l$|/L$", "L", names(out))
  names(out) <- gsub("/cm$", "cm", names(out))
  names(out) <- gsub("/", "-", names(out))
  names(out) <- gsub("\\#\\-", "num", names(out))
  names(out) <- gsub("\\(|\\)", "", names(out))
  names(out) <- gsub("\\%", "pct", names(out))
  names(out) <- gsub("F\\s", "_F", names(out))
  names(out) <- gsub("C\\u", "c\\u", names(out))
  names(out) <- gsub("^Nitrates$", "Nitrates_mgL", names(out))
  return(out)
}

epc_raw <- read_rwm(path, download_latest = TRUE)|>
  filter(AreaName=="Old Tampa Bay")|>
  mutate(Date=as.Date(SampleTime))

location<-epc_raw|>
  distinct(StationNumber, Latitude, Longitude)

epc_trim<-epc_raw|>
  select(-c("LabIDNumber", "StationID", "WINStation",
"Class", "WBID","HUC", "PKBasin",
"PrimaryStationType",      "Latitude",               "Longitude",               "YearMonth",
"SampleTime",              "AreaName",                "ProgramID",               "ProgramName",
"RunName",                 "TotalDepth",              "SampleDepth",             "AirTemp",
"SecchiDepth",             "Secchi_Q",                "Notes",               "Sample Collector",
"E_Coliform","E_ColiformQ"  ,  "Enterococci", "EnterococciQ",          "Fecal_Coliform"  ,
 "Fecal_ColiformQ"  ,       "Fecal_Strep",             "Fecal_StrepQ"   ,         "Total_Coliform" ,
 "Total_ColiformQ"))



names(epc_trim)
  # keep cols
  id_cols <- c("StationNumber", "Date")

# clean pairs

# ------------------------------------------------------------
# 3) Add "_value" to all measurement columns (exclude IDs and *_q)
# ------------------------------------------------------------
df_tagged <- epc_trim %>%
  rename_with(~ paste0(.x, "_value"),
              .cols = -all_of(id_cols) & !ends_with(c("Q-T","Q-M","Q-B","Q")))|>
    mutate(across(-all_of(id_cols), as.character))# ensure all measurement columns are character for pivoting))
# ------------------------------------------------------------
# 4) Pivot to long using the .value trick
#     Result columns: "result" (numeric), "qualifier" (character)
# ------------------------------------------------------------

  reshape_with_qualifiers_and_level <- function(df, id_cols) {
    stopifnot(all(id_cols %in% names(df)))

    library(dplyr)
    library(stringr)
    library(tidyr)

    # --- 1) Normalize column names ---
    # Move embedded Q immediately before level suffix into a trailing "_q"
    # Examples:
    #   "TNQ-T" -> "TN-T_q"
    #   "TPQ-M" -> "TP-M_q"
    #   "ChlaQ" -> "Chla_q"   (if any qualifiers without level)
    rename_qual <- function(nm) {
      nm <- sub("(.*)Q(-[TMB])$", "\\1\\2_q", nm)  # ...Q-T / Q-M / Q-B
      nm <- sub("Q$", "_q", nm)                    # ...Q (no level)
      nm
    }

    df1 <- df %>%
      # First, rename qualifier columns to *_q
      rename_with(
        rename_qual,
        .cols = -all_of(id_cols) & ends_with(c("Q-T", "Q-M", "Q-B", "Q"))
      ) %>%
      # Then, add "_value" to all remaining measurement columns
      rename_with(
        ~ paste0(.x, "_value"),
        .cols = -all_of(id_cols) & !ends_with("_q")
      ) %>%
      # Ensure all measurement/qualifier columns are character for a clean pivot
      mutate(across(-all_of(id_cols), as.character))

    # --- 2) Pivot longer using the .value trick ---
    df_long <- df1 %>%
      pivot_longer(
        cols = -all_of(id_cols),
        names_to   = c("parameter", ".value"),
        names_pattern = "^(.*)_(value|q)$",
        values_drop_na = FALSE
      ) %>%
      # Standardize column names
      rename(result = value, qualifier = q)

    # --- 3) Extract level from parameter and map to labels ---
    # parameter examples at this point: "TN-T", "TP-M", "DOC-B", "NH4" (no level)
    df_long <- df_long %>%
      mutate(
        level_code = str_extract(parameter, "-[TMB]$"),
        level = dplyr::recode(level_code,
                              `-T` = "Surface",
                              `-M` = "Middle",
                              `-B` = "Bottom",
                              .default = NA_character_),
        # Remove the trailing level suffix from parameter so it's just the analyte
        parameter = str_remove(parameter, "-[TMB]$")
      )


    df_long
  }

  df_long <- reshape_with_qualifiers_and_level(epc_trim, id_cols)|>
    mutate(Station=as.factor(StationNumber),result=as.numeric(result),mon=month(Date),Param=parameter,
           value=result,yr=year(Date),level=if_else(is.na(level),"Surface",level),lvl=as.factor(level))|>
           filter(!is.na(value))|>
           select(Station,Param,lvl,yr,mon,value,qualifier)

saveRDS(df_long,file.path(".","data","epc_ambient_long.rds"))

# declare within year sampling frequency for autocorrelation test
tsfreq<-12


##########################################################
# NEED to do this


check_disqual = function(code, comment, chars) {
  disqual = str_detect(code, str_c(chars, collapse = "|"))
  disqual2 = str_detect(comment, str_c(chars, collapse = "|"))
  disqual | disqual2
}

# characters to checked disqualification
chars1 = c("V", "Y", "\\?", "G", "N", "O", "F", "L", "Z")
chars2 = c("Q", "V", "Y", "\\?", "G", "N", "O", "F", "L", "Z")

pcdat<-readRDS(file.path(".","data","epc_ambient_long.rds"))|>
  mutate(qual2 = qualifier,
      value = if_else(value == 0, NA_real_, value),
      value = if_else(qualifier %in% c("U", "T"), value / 2, value),
      disqual = if_else(
      Param %in% c("E_coli","Enterococci"),
      check_disqual(qualifier, qual2, chars1),
      check_disqual(qualifier, qual2, chars2)
    ),
    value =case_when(disqual=="TRUE"~ NA_real_,
                      TRUE~value)
  )


# takes monthly median value
med<-df_long|>
  filter(yr>=2000 & yr<=2024)%>%
  arrange(Station,Param,yr,mon,lvl)%>%
  group_by(Station,Param,yr,mon,lvl)%>%
  summarize(med_val=median(value,na.action=na.pass)) # allow NA's to pass


# produces count for nonmissing values
cnt<-med|>
  filter(!is.na(med_val))%>%
  group_by(Station,Param,lvl)%>%
  summarize(c.nomiss=n(),grand_med=median(med_val,na.action=na.rm))%>%
  droplevels()


subit <- full_join(med, cnt, by = c("Station","Param","lvl")) %>%
  filter(c.nomiss > 59) %>%
  droplevels()

# Fill all months
ready <- subit %>%
  group_by(Station, Param, lvl) %>%
  complete(
    yr = full_seq(yr, 1),
    mon = 1:12
  ) %>%
  ungroup() %>%
  arrange(Station, Param, yr, mon, lvl) %>%
  mutate(value = med_val)   # keep your field name expected downstream

# count number of nonmissing obs by block
blocks <- ready |>
  group_by(Station, Param, lvl, mon) |>
  summarise(n = sum(!is.na(med_val)), .groups = "drop")

# RKT kicks out warnings for blocks with less than 4 observations and uses MK instead of SMK in those instances
low_blocks <- blocks |>
  filter(n < 4) |>
  arrange(Station, Param, lvl, mon)|>
  group_by(Station, Param, lvl) |>
  summarise(
    blocks_lt4 = paste0(mon, " (n=", n, ")", collapse = "; "),
    .groups = "drop"
  )

# kable table of low block
kable(low_blocks)|>
  kableExtra::kable_styling()


# make tmeseries plots
plot_WQtimeseries_pdf <- function(df, out_file,
                                  base_size = 12,
                                  year_step = 5) {
  # ---- Safe imports ----
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Please install 'ggplot2'")
  if (!requireNamespace("dplyr",   quietly = TRUE)) stop("Please install 'dplyr'")
  
  # ---- Ensure output directory exists ----
  out_dir <- dirname(out_file)
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }
  
  # ---- Ensure Date is Date ----
  if (!inherits(df$Date, "Date")) {
    df$Date <- as.Date(df$Date)
  }
  
  # ---- Open a PDF device and remember its id ----
  pdf_dev <- grDevices::pdf(file = out_file, width = 9, height = 4, onefile = TRUE, useDingbats = FALSE)
  on.exit({
    # Close the device we opened, only if it is still open
    devs <- grDevices::dev.list()
    if (!is.null(devs) && any(names(devs) == "pdf")) {
      grDevices::dev.off()
    }
  }, add = TRUE)
  
  # Verify the current device is indeed the PDF
  # (If not, force it.)
  cur_dev <- grDevices::dev.cur()
  # dev.cur() returns an integer id; pdf() returns NULL (invisibly) but sets cur device.
  # We'll just ensure a device is open and it's not RStudioGD
  if (is.null(grDevices::dev.list())) stop("No graphics device is open; 'pdf()' failed to open.")
  # If RStudio is current for some reason, try to switch to the last device (PDF should be the highest id)
  if (names(grDevices::dev.cur()) == "RStudioGD") {
    # Pick the highest-numbered device, which should be the PDF we just opened
    devs <- grDevices::dev.list()
    last_id <- as.integer(devs[length(devs)])
    grDevices::dev.set(which = last_id)
  }
  
  # ---- Unique Station Ã— Param Ã— lvl ----
  groups <- df |>
    dplyr::distinct(Station, Param, lvl)
  
  for (i in seq_len(nrow(groups))) {
    st <- groups$Station[i]
    pr <- groups$Param[i]
    lv <- groups$lvl[i]
    
    dat <- df |>
      dplyr::filter(Station == st, Param == pr, lvl == lv) |>
      dplyr::filter(!is.na(Date), !is.na(Value))
    
    # Skip if no usable rows
    if (nrow(dat) == 0) next
    
    # ---- X breaks (yearly, spaced) ----
    xmin <- min(dat$Date)
    xmax <- max(dat$Date)
    if (xmin == xmax) {
      x_breaks <- xmin
    } else {
      x_breaks <- seq(xmin, xmax, by = paste(year_step, "years"))
      # Ensure endpoints show
      #    if (!xmin %in% x_breaks) x_breaks <- c(xmin, x_breaks)
      #    if (!xmax %in% x_breaks) x_breaks <- c(x_breaks, xmax)
      x_breaks <- sort(unique(x_breaks))
    }
    
    # ---- Y limits (min/max by group), with small pad when flat ----
    ymin <- min(dat$Value, na.rm = TRUE)
    ymax <- max(dat$Value, na.rm = TRUE)
    if (is.finite(ymin) && is.finite(ymax) && ymin == ymax) {
      pad <- if (ymin == 0) 1 else 0.02 * abs(ymin)
      ymin <- ymin - pad
      ymax <- ymax + pad
    }
    
    p <- ggplot2::ggplot(dat, ggplot2::aes(x = Date, y = Value)) +
      ggplot2::geom_smooth(color = "blue") +
      ggplot2::geom_point(color = "red") +
      ggplot2::scale_x_date(
        breaks = x_breaks,
        labels = function(x) format(x, "%Y")
      ) +
      ggplot2::scale_y_continuous(limits = c(ymin, ymax)) +
      ggplot2::theme_minimal(base_size = base_size) +
      ggplot2::theme(
        plot.margin = grid::unit(c(15, 15, 15, 15), "mm")
      ) +
      ggplot2::labs(
        title = paste0("Time Series: ", pr, " at ", st, " (", lv, ")"),
        x = "Year",
        y = pr
      )
    
    # ---- Force drawing to the current (PDF) device,
    #      bypassing any masked print methods ----
    ggplot2:::print.ggplot(p)
  }
  
  invisible(out_file)
}                                           

#Usually would do this later but since we lose date, do here()
plotit<-ready|>
  mutate(Date=as.Date(paste(yr,mon,"15",sep="-")),Value=value) # add date for plotting (use 15th of month as midpoint)


# use function in BB_functions.r to make and save pdfs of timeseries plots
plot_WQtimeseries_pdf(
  df = plotit,
  out_file = "pdfs/WQ timeseries.pdf",
  year_step = 2   # show every 3rd year
)                                                                                           

dev.off()


########################
# Conduct Tests using function code saved in data folder
# low block warnings expected which are noted in output. Test result is standard nonseasonal mk in these cases
########################

source("rkt_func2.r")
output<-name(landrun,location)


########################
# Output results  as permanent datasets
########################


# Export to a txt file for GIS
write.table(output,"EPC OTB trends results.txt", sep=",",row.names = FALSE, col.names=TRUE)

# or use the leaflet package to plot directly from R using a ancillary program accessed via the github links below

  saveRDS(output, file = "EPC_OTB_trends_full_join.Rds")

# https://mikewessel.github.io/newPC/Trends.html
# https://github.com/mikewessel/newPC




