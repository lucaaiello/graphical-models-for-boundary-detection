# Data dictionary

These files are the aggregate inputs for the California SEER analysis. The
models use observed and expected counts for four cancer sites in the 58
California counties from January 2012 through December 2016. There are no
individual-level records in these files.

## `SIR_adjusted.csv`

One row per county and cancer site. The county label contains the five-digit
FIPS identifier. The pair of county FIPS and cancer site identifies a row.

| Column | Type | Meaning and unit |
|---|---|---|
| Unnamed first column | Integer | Exported row index. |
| `State.county` | Text | State and county label with FIPS code in parentheses. |
| `O_count` | Integer | Observed incident cancer cases, in cases. |
| `E_count` | Numeric | Expected incident cancer cases, in cases, using statewide California rates by age and sex. |
| `standard_ratio` | Numeric | Observed count divided by expected count, a unitless ratio. |
| `Site.code` | Category | `Lung and Bronchus`, `Esophagus`, `Larynx`, or `Colon and Rectum`. |

## `covariates.csv`

The county covariates come from the 2012–2016 American Community Survey.
California rows are selected using the `CA:` prefix. The percentage fields
are stored as zero-padded strings in hundredths of a percentage point. For
example, `01438` is 14.38%.

| Column | Type | Meaning and unit |
|---|---|---|
| `State_county` | Text | Geography label with FIPS code in parentheses for California counties. |
| `V_Persons_age_18_ACS_2012_2016` | Encoded numeric | Percentage of residents under age 18. |
| `V_Persons_age_65_ACS_2012_2016` | Encoded numeric | Percentage of residents aged 65 or older. |
| `VHighschooleducationACS2012201` | Encoded numeric | High-school education percentage as exported. |
| `VFamiliesbelowpovertyACS201220` | Encoded numeric | Percentage of families below the poverty threshold. |
| `V_Unemployed_ACS_2012_2016` | Encoded numeric | Unemployment percentage. |

## `smoking.csv`

| Column | Type | Meaning and unit |
|---|---|---|
| `County` | Text | California county name. |
| `Cigarette Smoking Rate` | Text | County smoking prevalence expressed as a percentage, such as `11.5%`. |

Both headers and values in this file can have trailing nonbreaking spaces.
The reported SEER analyses use smoking prevalence, the percentage of
residents aged 65 or older, and the family poverty percentage.

## `race.csv`, `sex.csv`, and `insurance.csv`

These supporting inputs record counts by geography and category in the
underlying export. They share the following columns.

| Column | Type | Meaning and unit |
|---|---|---|
| `State_county` | Text | Geography label with FIPS code in parentheses for California counties. |
| `Count` | Integer | Number of records in the category, in records. |
| `Row_Percent` | Numeric | Category share within the geography, in percent. |
| `Cumulative_Row_Percent` | Numeric | Cumulative category share in the export order, in percent. |

The category columns are `Race_recode_White_Black_Other` in `race.csv`,
`Sex` in `sex.csv`, and `Insurance_Recode_2007` in `insurance.csv`.
Blank percentage entries are missing values. These files are read in data
preparation and are outside the three-covariate specification used for the
reported SEER models.

See the [simulation guide](../../Simulation%20experiments/README.md) for the
frozen California design, model-setting identifiers, and synthetic-data
generation.
