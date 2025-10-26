# UTU_msc_tuuli

Data analysis for Tuuli's masters thesis at UTU. Fall 2025

## Structure:
The `_data_raw` directory should never be touched or modified! It includes raw data files obtained from instruments.

The `data` directory is where processed data projects should go. Usually, in an analysis workflow you will start with raw data, clean/organize it, perhaps transform it in some way, then save that product in data for later branches of the workflow.

The `R/Py` directories store analysis code/scripts for the project. I prefer to keep a separate directory for each analysis language I am using in the project, but you may, of course, combine all code, regardless of language, into a single directory structure if you prefer.

Note: You can create whatever kind of sub-directory structure you prefer within `_data_raw`, `data`, `R`, and `Py`. You can also create other new directories. 

## Availability

Data and code in this GitHub repository (<https://github.com/slhogle/UTU_msc_tuuli>) is provided under [GNU AGPL3](https://www.gnu.org/licenses/agpl-3.0.html).
