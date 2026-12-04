# fit the models, compare forecasts, and check numerical accuracy.
function runAnalysis()
    cases = prepareData()
    @assert length(cases) == 52
    metrics = []; paramsRows = []; predictionRows = []; checks = []
    for model in modelNames
        println("Fitting ", model, " to 52 complete weeks...")
        p, loss, converged = fitModel(model, cases)
        states = simulate(model, p)
        weekly = diff(states[1:7:365, 4])
        # fit eight weeks and forecast four weeks without updating parameters.
        pEarly, _, earlyConverged = fitModel(model, cases[1:8])
        earlyStates = simulate(model, pEarly; days=84)
        earlyWeekly = diff(earlyStates[1:7:end, 4])
        push!(metrics, (model, length(p), rmse(weekly, cases), mae(weekly, cases),
            rmse(earlyWeekly[9:12], cases[9:12]), mae(earlyWeekly[9:12], cases[9:12]), converged, earlyConverged))
        for (fitLabel, par) in (("full52", p), ("early8", pEarly))
            push!(paramsRows, (model, fitLabel, par[1], length(par)==4 ? par[4] : par[1], par[2], par[3],
                population*(1-par[3])-par[2], 1/7, 1.0, model=="SIRS" ? 1/180 : 0.0, par[1]/(1/7), par[1]*par[3]/(1/7)))
        end
        for week in 1:52
            push!(predictionRows, (model, week, startDate+Day(7week-1), cases[week], weekly[week],
                week <= 12 ? earlyWeekly[week] : "", week <= 8 ? "early_train" : week <= 12 ? "early_holdout" : "not_in_early_experiment"))
        end
        writeCsv(joinpath(resultsDir, "trajectory_$(model).csv"),
            ["day", "date_at_end_of_interval", "S", "I", "R", "C", "Re"],
            ((day, startDate+Day(day-1), states[day+1, 1], states[day+1, 2], states[day+1, 3], states[day+1, 4],
              (model=="TwoRateSIR" && day >= changeDay ? p[4] : p[1])/(1/7)*states[day+1, 1]/population) for day in 0:365))
        finer = simulate(model, p; dt=0.25)
        massError = maximum(abs.(sum(states[:, 1:3], dims=2) .- population))
        stepError = maximum(abs.(states[:, 4]-finer[:, 4]))
        @assert massError < 0.01 && minimum(states) >= -0.01 && minimum(diff(states[:, 4])) >= -0.01 && stepError < 1
        push!(checks, (model, massError, stepError, minimum(states[:, 1:3]), converged))
    end
    persistence = fill(cases[8], 4)
    push!(metrics, ("Persistence", 0, "", "", rmse(persistence, cases[9:12]), mae(persistence, cases[9:12]), "", ""))
    writeCsv(joinpath(resultsDir, "metrics.csv"), ["model", "free_parameters", "full52_rmse", "full52_mae", "early_holdout_rmse", "early_holdout_mae", "full_converged", "early_converged"], metrics)
    writeCsv(joinpath(resultsDir, "parameters.csv"), ["model", "fit", "beta1", "beta2", "I0", "S0_fraction", "R_initial", "gamma", "rho", "omega", "R0_model", "Re_initial"], paramsRows)
    writeCsv(joinpath(resultsDir, "weekly_predictions.csv"), ["model", "week", "week_end", "observed", "full_fit", "early_fit_or_forecast", "early_role"], predictionRows)
    writeCsv(joinpath(resultsDir, "numerical_checks.csv"), ["model", "population_error", "C_step_halving_error", "minimum_compartment", "optimizer_converged"], checks)
    sensitivity = []
    for (duration, rho) in ((5., 1.), (7., 1.), (10., 1.), (7., 0.75))
        p, _, converged = fitModel("SIR", cases; gamma=1/duration, rho)
        states = simulate("SIR", p; gamma=1/duration, rho)
        pred = diff(states[1:7:365, 4])
        push!(sensitivity, (duration, rho, p[1], p[2], p[3], p[1]*duration, p[1]*duration*p[3], rmse(pred, cases), converged))
    end
    writeCsv(joinpath(resultsDir, "sensitivity.csv"), ["infectious_days", "rho", "beta", "I0", "S0_fraction", "R0_model", "Re_initial", "rmse", "converged"], sensitivity)
    println("Analysis complete: results/")
end

