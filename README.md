# CLAMS: Comprehensive Lab Animal Monitoring System Analysis

[![R-CMD-check](https://github.com/hujkitchen/clams/workflows/R-CMD-check/badge.svg)](https://github.com/hujkitchen/clams/actions)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

## Overview

CLAMS is a comprehensive R package for analyzing metabolic data from Comprehensive Lab Animal Monitoring Systems. It provides a complete pipeline from raw data loading to publication-ready visualizations with circadian alignment and paired statistical comparisons.

## Key Features

- 7:00 AM circadian alignment for light cycle synchronization
- Flexible time period selection with multiple options
- Automatic paired t-tests with Bonferroni-adjusted p-values
- Publication-ready plots with light/dark cycle shading
- Significance annotations with brackets and stars
- Separate Dark and Light phase statistics
- Configuration presets for common scenarios
- Batch processing for multiple time periods

## Installation

```r
# Install from GitHub
devtools::install_github("hujkitchen/clams")

# Or install a specific version
devtools::install_github("hujkitchen/clams@v1.0.0")
```

### Dependencies

- R >= 4.0.0
- tidyverse, ggplot2, ggpubr, ggsci
- lubridate, rstatix, viridis, cli
- openxlsx, cowplot, gridExtra

## Quick Start

```r
library(clams)

# Step 1: Create metadata template (first time only)
run_clams_analysis("./clams_data/")

# Step 2: Fill in mouse_metadata.csv with group information

# Step 3: Run analysis
results <- run_clams_analysis(
  data_folder = "./clams_data/",
  time_period = "first_48h",
  align_to_7am = TRUE,
  paired_only = TRUE,
  show_pvalues = FALSE
)

# Step 4: View results
results$plots$Combined_Summary
head(results$statistics$paired_comparisons)
```

## Time Period Options

| Option | Description |
|--------|-------------|
| `first_48h` | First 48 hours (default, recommended) |
| `first_24h` | First 24 hours |
| `first_12h` | First 12 hours |
| `last_48h` | Last 48 hours |
| `last_24h` | Last 24 hours |
| `last_12h` | Last 12 hours |
| `full` | Entire recording period |
| `dark_phase` | Dark phases only (7PM-7AM) |
| `light_phase` | Light phases only (7AM-7PM) |
| `custom` | Custom range (requires start and end) |

## Configuration Presets

```r
# Acute metabolic response
apply_preset("acute")

# Chronic adaptation
apply_preset("chronic")

# Exploratory analysis
apply_preset("exploratory")

# Publication-ready
apply_preset("publication")

# Dark phase only
apply_preset("dark_only")

# Light phase only
apply_preset("light_only")
```

## Output Structure

```
output/
├── plots_first_48h_7am/
│   ├── Profile_VO2.pdf
│   ├── Profile_VCO2.pdf
│   ├── Profile_RER.pdf
│   ├── Profile_HEAT.pdf
│   ├── Profile_XTOT.pdf
│   ├── Combined_Profiles.pdf
│   ├── Comparison_VO2.pdf
│   ├── Comparison_VCO2.pdf
│   ├── Comparison_RER.pdf
│   ├── Comparison_HEAT.pdf
│   ├── Comparison_XTOT.pdf
│   ├── Summary_VO2.pdf
│   ├── Summary_VCO2.pdf
│   ├── Summary_RER.pdf
│   ├── Summary_HEAT.pdf
│   ├── Summary_XTOT.pdf
│   ├── Combined_Summary.pdf
│   ├── Intake_FEED1_ACC.pdf
│   ├── Intake_DRINK1_ACC.pdf
│   └── Significance_Heatmap.pdf
└── results_first_48h_7am/
    ├── binned_data.csv
    ├── statistics.csv
    ├── paired_statistics.csv
    ├── group_means.csv
    └── overall_means.csv
```

## Plot Types

### Time Course Profiles

Time course profiles show metabolic patterns over time with:

- Light/Dark cycle shading (gold for light, navy for dark)
- Day separators at 24-hour intervals
- SEM ribbons around mean lines
- LIGHT and DARK labels on each phase

### Group Comparisons

Boxplot comparisons between groups within each cycle:

- Boxplots with individual jittered data points
- Paired comparison brackets with significance stars
- Separate panels for Light and Dark phases

### Summary Bar Charts

Bar charts comparing groups with significance annotations:

- Groups on x-axis, faceted by Light/Dark cycle
- Error bars showing SEM
- Significance brackets for significant paired comparisons only
- Stars indicating significance level (* p<0.05, ** p<0.01, *** p<0.001)

## Statistical Methods

The package performs the following statistical analyses:

1. **Descriptive Statistics**: Mean, SEM, SD, and N for each group and cycle
2. **Unpaired t-tests**: For comparing two groups
3. **Paired t-tests**: For groups with equal sample sizes
4. **Bonferroni Correction**: Adjusted p-values for multiple comparisons
5. **ANOVA**: For three or more groups
6. **Tukey HSD**: Post-hoc tests following significant ANOVA

All statistics are calculated separately for Dark and Light phases.

### Output Statistics Columns

| Column | Description |
|--------|-------------|
| Variable | Metabolic variable name |
| Cycle | Light, Dark, or Overall |
| Test | Type of statistical test |
| Comparison | Groups compared |
| Statistic | Test statistic (t or F) |
| p_value | Raw p-value |
| p_adj | Bonferroni-adjusted p-value |
| Significant | Raw significance (p < 0.05) |
| Significant_adj | Adjusted significance (p_adj < 0.05) |

## Advanced Usage

### Custom Time Window

```r
results <- run_clams_analysis(
  data_folder = "./clams_data/",
  time_period = "custom",
  time_start = 12,
  time_end = 60
)
```

### Batch Analysis

```r
batch_results <- batch_clams(
  data_folder = "./clams_data/",
  time_periods = c("first_24h", "first_48h", "last_24h", "last_48h")
)
```

### Compare Specific Groups

```r
comparison <- compare_groups(
  data_folder = "./clams_data/",
  group1 = "Control",
  group2 = "Treatment"
)
```

### Custom Configuration

```r
set_analysis_options(
  align_to_7am = TRUE,
  paired_only = TRUE,
  show_pvalues = FALSE,
  output_dir = "my_results"
)

set_plot_options(
  width = 12,
  height = 8,
  dpi = 600
)
```

### Programmatic Access

```r
# Load and process data
data <- load_clams_data("./clams_data/", "mouse_metadata.csv")
binned <- bin_clams_data(data, time_bin = "1 hour")
stats <- analyze_statistics(binned)

# Generate specific plots
profiles <- generate_profiles(binned)
comparisons <- generate_comparisons(binned, stats)
summaries <- generate_summaries(binned, stats)

# Subset data
nd_data <- subset_by_group(data, c("ND_1", "ND_2"))
dark_data <- subset_by_cycle(data, "Dark")
window_data <- subset_by_time(data, 12, 60)
```

## Data Requirements

### CLAMS CSV Files

Your CLAMS CSV files should contain these columns:

- `DATE_TIME` or `Timestamp`: Date and time of measurement
- `VO2`: Oxygen consumption (ml/kg/hr)
- `VCO2`: Carbon dioxide production (ml/kg/hr)
- `RER`: Respiratory exchange ratio
- `HEAT`: Heat production (kcal/hr)
- `XTOT`: Total activity (counts)
- `XAMB`: Ambulatory activity (counts)
- `FEED1_ACC`: Cumulative food intake (g)
- `DRINK1_ACC`: Cumulative water intake (g)

### Metadata File

The `mouse_metadata.csv` file requires:

| Column | Description | Required |
|--------|-------------|----------|
| File_Name | CSV file name | Yes |
| Mouse_ID | Unique identifier | Yes |
| Group | Experimental group | Yes |
| Strain | Mouse strain | No |
| Sex | M or F | No |
| Age | Age in weeks | No |
| Treatment | Treatment | No |
| Diet | Diet type | No |
| Notes | Additional info | No |

## Configuration Management

### Save and Load Configuration

```r
# Save current settings
save_config("my_config.yml")

# Load saved settings
load_config("my_config.yml")

# Show current configuration
show_config()

# Reset to defaults
reset_config()
```

### Configuration Options

```r
# Time period
set_time_period("first_48h")
set_time_period("custom", start = 12, end = 60)

# Analysis options
set_analysis_options(
  align_to_7am = TRUE,
  normalize_groups = TRUE,
  paired_only = TRUE,
  show_pvalues = FALSE,
  verbose = TRUE,
  output_dir = "output",
  significance_level = 0.05
)

# Plot options
set_plot_options(
  width = 14,
  height = 10,
  dpi = 300,
  color_palette = "aaas",
  light_color = "#FFD700",
  dark_color = "#2C3E50"
)
```

## Troubleshooting

### "No CSV files found"

Check that your data folder path is correct and contains `.csv` files.

```r
list.files("./clams_data/", pattern = ".csv")
```

### "Metadata file not found"

Run the analysis once to create the template, fill it in, then run again.

```r
create_metadata_template("./clams_data/", "mouse_metadata.csv")
```

### "Groups lost during filtering"

Some groups may not have data in the selected time window. Try:

```r
# Use a wider window
run_clams_analysis(time_period = "full")

# Or align to 7AM
run_clams_analysis(align_to_7am = TRUE)
```

### "Insufficient data"

Check that your CSV files have the expected CLAMS columns:

```r
data <- read.csv("./clams_data/mouse1.csv")
names(data)
```

### Validate Configuration

```r
validate_config()
```

## Documentation

```r
# Package help
?clams
help(package = "clams")

# Function help
?run_clams_analysis
?load_clams_data
?analyze_statistics
?generate_profiles

# Vignette
vignette("clams-analysis")
browseVignettes("clams")
```

## Contributing

Contributions are welcome. Please follow these steps:

1. Fork the repository
2. Create a feature branch (`git checkout -b feature/amazing-feature`)
3. Commit your changes (`git commit -m 'Add amazing feature'`)
4. Push to the branch (`git push origin feature/amazing-feature`)
5. Open a Pull Request

## Citation

If you use CLAMS in your research, please cite:

```r
citation("clams")
```

## License

This package is licensed under the MIT License. See the [LICENSE](LICENSE) file for details.

## Author

- **Junqing Hu** - [hujunqing@swjtu.edu.cn](mailto:hujunqing@swjtu.edu.cn)
- GitHub: [@hujkitchen](https://github.com/hujkitchen)
- ORCID: [0000-0002-1854-4298](https://orcid.org/0000-0002-1854-4298)

## Acknowledgments

Built with the following excellent R packages:

- [tidyverse](https://www.tidyverse.org/) for data manipulation
- [ggplot2](https://ggplot2.tidyverse.org/) for visualization
- [ggpubr](https://rpkgs.datanovia.com/ggpubr/) for publication-ready plots
- [ggsci](https://nanx.me/ggsci/) for scientific color palettes
- [lubridate](https://lubridate.tidyverse.org/) for datetime handling
- [cli](https://cli.r-lib.org/) for console output styling
- [rstatix](https://rpkgs.datanovia.com/rstatix/) for statistical tests
- [viridis](https://sjmgarnier.github.io/viridis/) for colorblind-friendly palettes

---

<div align="center">
  <sub>Built for metabolic researchers</sub>
</div>
```
