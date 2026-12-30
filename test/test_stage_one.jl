@testset "Files of the merit data" begin
    for (folder, implementation) in ((STAGGERED, "both"), (COMMON, "blended"))
        path = mktempdir()
        expected = read_text(joinpath(folder, "init.csv"))
        init = quiet(() -> create_init_csv(expected.silo_name, "1989", "2000", expected.treatment_time; filepath = path))
        @test init == expected == read_text(joinpath(path, "init.csv"))
        quiet(() -> create_diff_df(joinpath(path, "init.csv"), "yyyy", "year"; covariates = ["asian", "black", "male"],
                                   implementation = implementation, filepath = path, filename = "diff.csv"))
        @test read_text(joinpath(path, "diff.csv")) == read_text(joinpath(folder, "empty_diff_df.csv"))
    end
end

@testset "Silo names, times and covariates" begin
    path = mktempdir()
    init = quiet(() -> create_init_csv([71, 73.0], 1989, 2000, [1991, "control"]; covariates = ["x1", "x2"], filepath = path))
    @test init.silo_name == ["71", "73"] && init.treatment_time == ["1991", "control"] && init.covariates == ["x1;x2", "x1;x2"]
    # Names with commas and quotation marks
    quiet(() -> create_init_csv(["a, \"b\"", "c"], Date(2000), Date(2004), [Date(2002), "control"]; filepath = path))
    @test quiet(() -> create_diff_df(joinpath(path, "init.csv"), "yyyy-mm-dd", "year"; filepath = path)).silo_name == ["a, \"b\"", "c"]
end

@testset "Implementation" begin
    path = mktempdir()
    quiet(() -> create_init_csv(["a", "b", "c"], "2000", "2004", ["2002", "2003", "control"]; filepath = path))
    for (implementation, text) in ("both" => "blended;region", "all" => "blended;region", ["region", "blended"] => "region;blended")
        table = quiet(() -> create_diff_df(joinpath(path, "init.csv"), "yyyy", "year"; implementation = implementation, filepath = path))
        @test all(==(text), table.implementation)
    end
end

@testset "Errors" begin
    path = mktempdir()
    init(silos, times; options...) = create_init_csv(silos, "2000", "2004", times; filepath = path, options...)
    for (silos, times, message) in ((["a", "b", "c"], ["2002", "control"], "must have the same"), (["a"], ["2002"], "at least two silos"),
                                    (["a", "a"], ["2002", "control"], "more than once"), (["a", "b"], ["2002", "2003"], "control"),
                                    (["a", "b"], ["control", "control"], "date"), (["a", "b"], ["2002m1", "control"], "same date format"),
                                    (["a/b", "c"], ["2002", "control"], "names have a slash: a/b"))
        @test gives_error(() -> init(silos, times), message)
    end
    @test gives_error(() -> init(["a", "b"], ["2002", "control"]; filename = "init.txt"), ".csv")
    @test gives_error(() -> init(["a", "b"], ["2002", "control"]; filepath = joinpath(path, "none")), "does not exist")

    quiet(() -> init(["a", "b", "c"], ["2002", "2004", "control"]))
    function diff_df(; file = "init.csv", date_format = "yyyy", freq = "year", options...)
        create_diff_df(joinpath(path, file), date_format, freq; filepath = path, options...)
    end
    for (options, message) in (((date_format = "yy",), "'date_format' must be one of"), ((date_format = "yyyy-mm-dd",), "does not match the date format"),
                               ((freq = "decade",), "'freq' must be one of"), ((freq_multiplier = 0,), "positive integer"),
                               ((freq_multiplier = 10,), "only one period"), ((implementation = "int",), "'implementation' must be"),
                               ((weights = "standard",), "'weights' must be one of"), ((file = "nothing.csv",), "could not be found"))
        @test gives_error(() -> diff_df(; options...), message)
    end
end

@testset "Files made by hand" begin
    path = mktempdir()
    file = joinpath(path, "init.csv")
    table() = create_diff_df(file, "mm/dd/yyyy", "year"; filepath = path)
    write(file, "silo_name,start_time,end_time,treatment_time,covariates\na,1/1/2010,12/31/2017,7/1/2013,\"age, educ\"\n",
          "b,1/1/2010,12/31/2017,10/15/2014,\nc,1/1/2010,12/31/2017,control,\n")
    diff_df = quiet(table)
    @test diff_df.gvar[1] == "01/01/2014" && all(==("age;educ"), diff_df.covariates)
    for (content, message) in ((b"silo_name;start_time\na;2000\n", "semicolons between the values"),
                               (b"silo_name,start_time\nQu\xe9bec,2000\n", "not saved as UTF-8"),
                               (b"Silo,Start\na,2000\n", "must have the columns"))
        write(file, content)
        @test gives_error(table, message)
    end
end

@testset "Warnings" begin
    path = mktempdir()
    for (times, multiplier, message) in ((["2002", "2009", "control"], nothing, "treated after the end time"),
                                         (["2000", "2004", "control"], nothing, "treated at or before the start time"),
                                         (["2003", "2004", "control"], 2, "THE ESTIMATES MAY BE BIASED"))
        quiet(() -> create_init_csv(["a", "b", "c"], "2000", "2004", times; filepath = path))
        @test gives_warning(() -> create_diff_df(joinpath(path, "init.csv"), "yyyy", "year"; freq_multiplier = multiplier, filepath = path), message)
    end
end

@testset "Date formats" begin
    path = mktempdir()
    formats = undid_date_formats()
    @test formats.example[formats.date_format .== "yyyy-mm-dd"] == ["1990-08-25"]
    for (date_format, example) in eachrow(formats)
        date = UnDiD.parse_date(example, date_format)
        @test date == Date(1990, occursin("m", date_format) ? 8 : 1, occursin("dd", date_format) ? 25 : 1)
        @test UnDiD.format_date(date, date_format) == example
    end
    for (date_format, start, stop, treatment) in (("yyyy/mm/dd", "2000/01/01", "2003/12/31", "2002/01/01"), ("ddmonyyyy", "01jan2000", "31dec2003", "01jan2002"),
                                                  ("yyyym00", "2000m1", "2003m12", "2002m1"), ("mm/dd/yyyy", "01/01/2000", "12/31/2003", "01/01/2002"))
        quiet(() -> create_init_csv(["a", "b"], start, stop, [treatment, "control"]; filepath = path))
        table = quiet(() -> create_diff_df(joinpath(path, "init.csv"), date_format, "year"; filepath = path))
        @test table.common_treatment_time == [treatment, treatment]
    end
end

@testset "Periods" begin
    periods(args...) = UnDiD.analysis_periods(args...)
    @test periods(Date(2000, 1, 31), Date(2000, 4, 30), "1 month", [Date(2000, 2, 29)]) == [Date(2000, 1, 31), Date(2000, 2, 29), Date(2000, 3, 31), Date(2000, 4, 30)]
    @test periods(Date(2000, 1, 31), Date(2000, 4, 30), "1 month", [Date(2000, 2, 28)])[2:3] == [Date(2000, 2, 29), Date(2000, 3, 31)]
    # A treatment time after the start of the last period adds one more period
    starts = periods(Date(2000), Date(2002, 12, 31), "1 year", [Date(2002, 7, 1)])
    @test starts == Date.(2000:2003) && UnDiD.match_treatment_times([Date(2002, 7, 1)], starts) == [4]
    dates = [Date(1999, 12, 31), Date(2000), Date(2002, 6, 30), Date(2002, 7, 1), Date(2003)]
    @test UnDiD.match_dates(dates, starts, Date(2002, 12, 31), [Date(2002, 7, 1)]) == [0, 1, 3, 4, 0]
end

@testset "Files go to a temporary folder by default" begin
    path = mktempdir()
    withenv("TMPDIR" => path, "TMP" => path, "TEMP" => path) do
        quiet(() -> create_init_csv(["a", "b"], "2000", "2004", ["2002", "control"]))
        quiet(() -> create_diff_df(joinpath(path, "init.csv"), "yyyy", "year"))
        data = DataFrame(year = repeat(2000:2004, 2), y = 1:10)
        quiet(() -> undid_stage_two(joinpath(path, "empty_diff_df.csv"), "a", data, "year", "y"))
    end
    @test issubset(["init.csv", "empty_diff_df.csv", "trends_data_a.csv"], readdir(path)) && !("filled_diff_df_a.csv" in readdir(path))
end
