# save a table with a header.
function writeCsv(path, header, rows)
    open(path, "w") do io
        println(io, join(header, ','))
        for row in rows
            println(io, join(row, ','))
        end
    end
end

# read Denmark case totals and calculate weekly reports.
function prepareData()
    mkpath(dataDir); mkpath(resultsDir)
    rawPath = joinpath(dataDir, "jhu_confirmed_global.csv")
    isfile(rawPath) || Downloads.download(sourceUrl, rawPath)
    raw = readdlm(rawPath, ',', Any; quotes=true)
    # select Denmark without Greenland or the Faroe Islands.
    rows = findall(i -> string(raw[i, 2]) == "Denmark" && isempty(string(raw[i, 1])), 2:size(raw, 1))
    length(rows) == 1 || error("Expected exactly one national Denmark row")
    rowIndex = collect(2:size(raw, 1))[only(rows)]
    parseDate(s) = begin
        m, d, y = parse.(Int, split(string(s), '/'))
        Date(2000 + y, m, d)
    end
    dates = parseDate.(raw[1, 5:end])
    values = Float64.(raw[rowIndex, 5:end])
    indices = findall(d -> startDate - Day(1) <= d <= endDate, dates)
    dates, values = dates[indices], values[indices]
    @assert dates == collect(startDate-Day(1):Day(1):endDate)
    dailyCases = diff(values)
    all(isfinite, dailyCases) || error("Missing case values")
    minimum(dailyCases) >= 0 || error("Negative revision detected; review before fitting")
    baseline = values[1]
    writeCsv(joinpath(dataDir, "denmark_daily.csv"),
        ["date", "day", "total_cases", "new_reported_cases", "period_cumulative_cases"],
        ((dates[i+1], i, Int(values[i+1]), Int(dailyCases[i]), Int(values[i+1]-baseline)) for i in eachindex(dailyCases)))
    weeks = length(dailyCases) ÷ 7
    weeklyCases = [sum(dailyCases[7w-6:7w]) for w in 1:weeks]
    writeCsv(joinpath(dataDir, "denmark_weekly.csv"),
        ["week", "start_date", "end_date", "day_end", "reported_cases", "period_cumulative_cases"],
        ((w, startDate+Day(7w-7), startDate+Day(7w-1), 7w, Int(weeklyCases[w]), Int(sum(weeklyCases[1:w]))) for w in 1:weeks))
    open(joinpath(dataDir, "provenance.txt"), "w") do io
        println(io, "Source: JHU CSSE COVID-19 Data (CC BY 4.0)")
        println(io, "URL: ", sourceUrl)
        println(io, "SHA256: ", bytes2hex(sha256(read(rawPath))))
        println(io, "Included snapshot downloaded: 2026-11-30; analysis rerun: ", today())
        println(io, "Row: Country/Region=Denmark; Province/State empty. Excludes Greenland and Faroe Islands.")
        println(io, "Baseline end of 2021-11-27: ", Int(baseline))
        println(io, "End of 2022-11-27: ", Int(values[end]))
        println(io, "365 daily observations; 52 complete Sunday-Saturday weeks; final Sunday retained in daily data only.")
        println(io, "Daily counts are cumulative differences, including revisions and delayed reports; zeros are retained.")
        println(io, "Negative daily differences: ", count(<(0), dailyCases))
    end
    weeklyCases
end

