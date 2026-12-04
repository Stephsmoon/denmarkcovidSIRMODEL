# denmark covid-19: SIR, two-rate SIR, and SIRS.
# julia --project=. covid_sir.jl

using Dates, Downloads, DelimitedFiles, Statistics, SHA, Optim

const rootDir = @__DIR__
const dataDir = joinpath(rootDir, "data")
const resultsDir = joinpath(rootDir, "results")
const population = 5_873_420.0
const startDate = Date(2021, 11, 28)
const endDate = Date(2022, 11, 27)
const changeDay = Dates.value(Date(2022, 1, 1) - startDate)
const sourceUrl = "https://raw.githubusercontent.com/CSSEGISandData/COVID-19/master/csse_covid_19_data/csse_covid_19_time_series/time_series_covid19_confirmed_global.csv"
const modelNames = ("SIR", "TwoRateSIR", "SIRS")

include("data_io.jl")

# calculate the compartment flows directly from the equations.
function derivative(state, β, γ, ω, ρ, P)
    S, I, R, C = state
    dS = -β*S*I/P + ω*R
    dI =  β*S*I/P - γ*I
    dR =  γ*I - ω*R
    dC =  ρ*β*S*I/P
    return (dS, dI, dR, dC)
end

addScaled(a, b, scale) = ntuple(j -> a[j]+scale*b[j], 4)

# solve the equations with fourth-order Runge-Kutta steps.
function simulate(model, params; days=365, gamma=1/7, rho=1.0, immunityDays=180.0, dt=0.5)
    beta1, infected0, susceptibleFraction = params[1:3]
    beta2 = model == "TwoRateSIR" ? params[4] : beta1
    omega = model == "SIRS" ? 1/immunityDays : 0.0
    # use fractions with P = 1 during integration; return people afterward.
    state = (susceptibleFraction, infected0/population, 1-susceptibleFraction-infected0/population, 0.0)
    output = zeros(days+1, 4)
    output[1, :] .= state
    substeps = round(Int, 1/dt)
    @assert isapprox(substeps*dt, 1.0)
    for day in 1:days
        for substep in 1:substeps
            time = day-1+(substep-0.5)*dt
            beta = time < changeDay ? beta1 : beta2
            k1 = derivative(state, beta, gamma, omega, rho, 1.0)
            k2 = derivative(addScaled(state, k1, dt/2), beta, gamma, omega, rho, 1.0)
            k3 = derivative(addScaled(state, k2, dt/2), beta, gamma, omega, rho, 1.0)
            k4 = derivative(addScaled(state, k3, dt), beta, gamma, omega, rho, 1.0)
            state = ntuple(j -> state[j]+dt*(k1[j]+2k2[j]+2k3[j]+k4[j])/6, 4)
        end
        output[day+1, :] .= state
    end
    output .* population
end

# keep transmission positive and susceptibility between zero and one.
function decodeParams(q)
    beta, infected = exp(q[1]), exp(q[2])
    fraction = 1/(1+exp(-q[3]))
    length(q) == 4 ? [beta, infected, fraction, exp(q[4])] : [beta, infected, fraction]
end
function encodeParams(p)
    q = [log(p[1]), log(p[2]), log(p[3]/(1-p[3]))]
    length(p) == 4 ? vcat(q, log(p[4])) : q
end

# fit weekly cases from twelve starting guesses.
function fitModel(model, cases; gamma=1/7, rho=1.0, immunityDays=180.0)
    objective = q -> begin
        maximum(abs.(q)) > 25 && return 1e12
        p = decodeParams(q)
        beta, infected, fraction = p[1:3]
        (0.01 <= beta <= 2 && 1 <= infected <= 0.1population && 0.01 <= fraction <= 0.999 && fraction+infected/population < 1) || return 1e12
        length(p) == 4 && !(0.01 <= p[4] <= 2) && return 1e12
        states = simulate(model, p; days=7length(cases), gamma, rho, immunityDays)
        all(isfinite, states) && minimum(states[:, 1:3]) >= -1e-5 || return 1e12
        predicted = diff(states[1:7:end, 4])
        mean(((predicted-cases)/100_000).^2)
    end
    fits = []
    for fraction in (0.60, 0.80, 0.96), beta in (0.22, 0.35), infected in (1_000., 15_000.)
        p = model == "TwoRateSIR" ? [beta, infected, fraction, beta] : [beta, infected, fraction]
        method = NelderMead(initial_simplex=Optim.AffineSimplexer(a=0.15, b=1.0),
                            parameters=Optim.FixedParameters())
        options = Optim.Options(iterations=2400, g_tol=1e-12)
        result = optimize(objective, encodeParams(p), method, options)
        push!(fits, (Optim.minimizer(result), Optim.minimum(result), Optim.converged(result)))
    end
    best = fits[argmin([f[2] for f in fits])]
    best[2] < 1e11 || error("No feasible fit for $model")
    decodeParams(best[1]), best[2], best[3]
end
# calculate prediction errors in cases per week.
rmse(a, b) = sqrt(mean((a-b).^2))
mae(a, b) = mean(abs.(a-b))

include("analysis.jl")
include("plot_results.jl")

# run the analysis and save the blue figures.
function main()
    runAnalysis()
    makePlots()
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
