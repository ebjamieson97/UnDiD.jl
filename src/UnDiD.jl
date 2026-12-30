"""
Difference-in-differences with unpoolable data (UN-DID).

The silos' data stay where they are: every silo only shares summary statistics in CSV files. The steps are:

1. [`create_init_csv`](@ref) and [`create_diff_df`](@ref) create the CSV file that is sent to every silo.
2. [`undid_stage_two`](@ref) is run by every silo on its own data.
3. [`undid_stage_three`](@ref) combines the CSV files of all silos into ATTs with standard errors and p-values.

The estimator is that of Karim, Webb, Austin & Strumpf (2026), "Difference-in-Differences with Unpoolable Data",
https://arxiv.org/abs/2403.15910.
"""
module UnDiD

using DataAPI
using DataFrames
using Dates
using DelimitedFiles
using Distributions
using LinearAlgebra
using Printf
using Random
using Statistics
using StatsAPI

import StatsAPI: coef, coefnames, stderror

include("checks.jl")
include("periods.jl")
include("csv_files.jl")
include("stage_one.jl")
include("first_stage.jl")
include("stage_two.jl")
include("inference.jl")
include("common_adoption.jl")
include("staggered_adoption.jl")
include("stage_three.jl")
include("results.jl")
include("plots.jl")

export create_init_csv, create_diff_df, undid_stage_two, undid_stage_three, undid_date_formats
export UnDiDResult, coef, coefnames, stderror

end
