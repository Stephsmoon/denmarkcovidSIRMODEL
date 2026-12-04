# create the figures from the saved Julia results.
ENV["GKSwstype"] = "100"
using Plots, Dates, DelimitedFiles, Statistics

# read a named column from a CSV file.
function readColumn(path, name)
    values, header = readdlm(path, ',', Any; header=true)
    return values[:, findfirst(==(name), vec(header))]
end

# save a high-resolution image and a vector PDF.
function savePlot(figure, name)
    folder = joinpath(@__DIR__, "figures")
    mkpath(folder)
    savefig(figure, joinpath(folder, name * ".png"))
    savefig(figure, joinpath(folder, name * ".pdf"))
end

# draw the observed data, model fits, forecasts, and numerical states.
function makePlots()
    default(fontfamily="DejaVu Sans", size=(1100, 620), dpi=180,
            linewidth=2.4, gridalpha=0.12, background_color=:white,
            foreground_color="#19354d", legendfontsize=9, guidefontsize=11,
            titlefontsize=13, tickfontsize=9, margin=6Plots.mm)
    colors = ["#153e75", "#247fb5", "#64b5d9"]
    styles = [:solid, :dash, :dashdot]
    labels = ["Basic SIR", "Two-rate SIR", "SIRS: 180-day mean protection"]
    models = ["SIR", "TwoRateSIR", "SIRS"]
    observedColor = "#344c64"
    dailyPath = joinpath(@__DIR__, "data", "denmark_daily.csv")
    weeklyPath = joinpath(@__DIR__, "data", "denmark_weekly.csv")
    predictions = readdlm(joinpath(@__DIR__, "results", "weekly_predictions.csv"), ',', Any; skipstart=1)
    daily = Float64.(readColumn(dailyPath, "new_reported_cases"))
    weekly = Float64.(readColumn(weeklyPath, "reported_cases"))
    cumulative = Float64.(readColumn(dailyPath, "period_cumulative_cases"))
    total = Float64.(readColumn(dailyPath, "total_cases"))
    days, weeks = 1:365, 7:7:364
    dateTicks = ([1, 66, 125, 186, 247, 308, 365],
                 ["Nov 28", "Feb 1", "Apr 1", "Jun 1", "Aug 1", "Oct 1", "Nov 27"])
    average = [mean(daily[d-6:d]) for d in 7:365]

    a = plot(days, daily/1000; color="#bbd5e8", label="Daily", linewidth=1,
             title="New reported cases", ylabel="Cases per day (thousands)", xticks=dateTicks)
    plot!(a, 7:365, average/1000; color=colors[1], label="7-day average")
    vline!(a, [103]; color=observedColor, linestyle=:dash, label="Testing change: Mar 10")
    b = plot(days, total/1e6; color=colors[1], label="Pandemic total",
             title="Cumulative cases", ylabel="Reported cases (millions)", xticks=dateTicks)
    plot!(b, days, cumulative/1e6; color=colors[2], linestyle=:dash, label="Since study start")
    savePlot(plot(a, b; layout=(1, 2), size=(1400, 520)), "01_observed_data")

    a = scatter(weeks, weekly/1000; color=observedColor, markersize=3, label="Observed",
                ylabel="Cases per week (thousands)", title="Full-year retrospective fits", xticks=dateTicks)
    b = plot(days, cumulative/1e6; color=observedColor, label="Observed",
             ylabel="Cumulative reports (millions)", xlabel="Reporting date, 2021–2022", xticks=dateTicks)
    for j in 1:3
        rows = predictions[predictions[:, 1] .== models[j], :]
        fitted = Float64.(rows[:, 5])
        trajectory = joinpath(@__DIR__, "results", "trajectory_$(models[j]).csv")
        plot!(a, weeks, fitted/1000; color=colors[j], linestyle=styles[j], label=labels[j])
        plot!(b, 0:365, Float64.(readColumn(trajectory, "C"))/1e6;
              color=colors[j], linestyle=styles[j], label=labels[j])
    end
    savePlot(plot(a, b; layout=(2, 1), size=(1100, 850)), "02_model_comparison")

    forecastTicks = ([7, 21, 35, 49, 63, 77, 84],
                     ["Dec 4", "Dec 18", "Jan 1", "Jan 15", "Jan 29", "Feb 12", "Feb 19"])
    a = plot(; title="Eight training weeks and four forecast weeks", xticks=forecastTicks,
             xlabel="Week ending, 2021–2022", ylabel="Cases per week (thousands)", legend=:topleft)
    vspan!(a, [57, 84]; fillcolor="#e3f0fa", fillalpha=0.7, label="Withheld weeks")
    for j in 1:3
        rows = predictions[(predictions[:, 1] .== models[j]) .& (Int.(predictions[:, 2]) .<= 12), :]
        predicted = Float64.(rows[:, 6])/1000
        plot!(a, 7:7:56, predicted[1:8]; color=colors[j], label=labels[j])
        plot!(a, 56:7:84, predicted[8:12]; color=colors[j], linestyle=:dash, label="")
    end
    plot!(a, [56, 84], fill(weekly[8]/1000, 2); color=observedColor,
          linestyle=:dot, label="Last-week persistence")
    scatter!(a, 7:7:84, weekly[1:12]/1000; color=observedColor, markersize=4, label="Observed")
    savePlot(a, "03_early_holdout")

    trajectory = joinpath(@__DIR__, "results", "trajectory_SIR.csv")
    a = plot(; title="Basic SIR compartments", xlabel="Model day", ylabel="People (millions)")
    for (j, name) in enumerate(["S", "I", "R"])
        plot!(a, 0:365, Float64.(readColumn(trajectory, name))/1e6;
              color=colors[j], linestyle=styles[j], label=name)
    end
    b = plot(0:365, Float64.(readColumn(trajectory, "Re")); color=colors[1], label="Effective R",
             title="Effective reproduction number", xlabel="Model day", ylabel="Expected secondary infections")
    hline!(b, [1]; color=colors[2], linestyle=:dash, label="Growth threshold")
    savePlot(plot(a, b; layout=(1, 2), size=(1400, 520)), "04_sir_compartments")

    a = plot(; title="Observed minus fitted weekly cases", xlabel="Week ending, 2021–2022",
             ylabel="Residual (thousands of cases)", xticks=dateTicks)
    for j in 1:3
        rows = predictions[predictions[:, 1] .== models[j], :]
        residual = (Float64.(rows[:, 4]) - Float64.(rows[:, 5]))/1000
        plot!(a, weeks, residual; color=colors[j], linestyle=styles[j], label=labels[j])
    end
    hline!(a, [0]; color=observedColor, linewidth=1, label="")
    savePlot(a, "05_residuals")
    println("Five blue figures saved as PNG and PDF: figures/")
end

if abspath(PROGRAM_FILE) == @__FILE__
    makePlots()
end
