"""
A colony is a population of creatures in a genetic algorithm. It is the colony that evolves from one generation to the next, converging toward an optimal state of community fitness.

To simplify this help, we use the alias
```julia
import
    PhysicalFields as PF
```

# Type Colony

```julia
struct Colony
    # Fields pertaining to the creatures of a colony.
    probability_mutation::Real
    probability_crossover::Real
    probability_immigrant::Real
    parameters_min::Parameters
    parameters_max::Parameters
    parameters_constrained::Vector{Tuple{UInt8,UInt8}}
    significant_figures::UInt8
    # Fields pertaining to the colony.
    population::UInt16
    generations::UInt16
    combatants::UInt8
    generation::PF.MInteger
    males::PF.MInteger
    females::PF.MInteger
    elite_♂::Creature
    elite_♀::Creature
    adults::Vector{Creature}
    children::Vector{Creature}
end
```

## Constructors

The constructor most likely to be called by a user.

```julia
colony = Colony(probability_mutation::Real, 
                probability_crossover::Real, 
                probability_immigrant::Real,
                parameters_alien::Parameters,
                parameters_min::Parameters,
                parameters_max::Parameters, 
                parameters_constrained::Vector{Tuple{UInt8,UInt8}}, 
                significant_figures::UInt8)
```
where
1. *probability_mutation* is the probability of a gene mutation occurring at conception, i.e., a gene swapping its expression. Typically this is at a low value, e.g., < 0.01.
2. *probability_crossover* is the probability of a crossover event occurring at conception, i.e., the splitting and pairing of chromosomes coming from two parents. Typically this is at a large value, e.g., > 0.95.
3. *probability_immigrant* is the probability of introducing an immigrant into tournament play (mate selection) after the first generation. Typically, this is at a low value, e.g., 1 or 2 per population size.
4. *parameters_alien* is the user's best guess for parameters θ. If the user doesn't have a best guess, then the user should send `parameters_alien = nothing` to the constructor.
5. *parameters_min* are lower bounds for the parameters θ being sought.
6. *parameters_max* are upper bounds for the parameters θ being sought.
7. *parameters_constrained* are tuples of indices (left, right) that impose an inequality constraint, viz.: `θ[left] < θ[right]`. If there are no constraints, then the user should send `parameters_constrained = nothing` to the constructor.
8. *significant_figures* is the number of significant figures of accuracy sought in a final polution for the parameters. There is a strong correlation between this value and how long it will take to get a solution. Values of 4 or 5 are common. Acceptable values are bound to the interval [1…8].

### **NOTE**:

If a minimum parameter equals its maximum parameter at any given index in the sense that `parameters_min[i] ≈ parameters_max[i]` at say index i, then that model parameter, i.e., θ[i], will be taken to be fixed at the value of this collapsed range.

## Full constructor (used, e.g., by JSON)

```julia
colony = Colony(probability_mutation::Real,
                probability_crossover::Real,
                probability_immigrant::Real,
                parameters_min::Parameters,
                parameters_max::Parameters,
                parameters_constrained::Vector{Tuple{UInt8,UInt8}},
                significant_figures::UInt8,
                population::UInt16,
                generations::UInt16,
                combatants::UInt8,
                generation::PF.MInteger,
                males::PF.MInteger,
                females::PF.MInteger,
                elite_♂::Creature,
                elite_♀::Creature,
                adults::Vector{Creature},
                children::Vector{Creature})
```
whose arguments, in addition to those of the first constructor, are:
1. *population* establishes how many creatures comprise the colony. This is fixed from one generation to the next, and is established through a formula derived from probability theory by D. Goldberg (2002).
2. *generations* specifies the number of generations estimated to achieve convergence for the parameters sought, in a statistical sense. This is established through a formula derived from probability theory by D. Goldberg (2002).
3. *combatants* specifies how many parents are paired for mate selection.
4. *generation* is a counter representing the current generation along a solution path that will end when `generation == generations`.
5. *males* is a tally of the number of men in the current population.
6. *females* is a tally of the number of women in the current population.
7. *elite_♂* is the most fit male creature in the current population.
8. *elite_♀* is the most fit female creature in the current population.
9. *adults* is a vector of creatures comprising the current generation, viz., those who can mate.
10. *children* is a vector holding the newly conceived creatures belonging to the next generation.

## Methods

Its associated methods include:
    `advance!`, `report`, `toFile` and `fromFile`.
"""
struct Colony
    # Fields pertaining to the creatures of a colony.
    probability_mutation::Real
    probability_crossover::Real
    probability_immigrant::Real
    parameters_min::Parameters
    parameters_max::Parameters
    parameters_constrained::Vector{Tuple{UInt8,UInt8}}
    significant_figures::UInt8
    # Fields pertaining to the colony.
    population::UInt16
    generations::UInt16
    combatants::UInt8
    generation::PF.MInteger
    males::PF.MInteger
    females::PF.MInteger
    elite_♂::Creature
    elite_♀::Creature
    adults::Vector{Creature}
    children::Vector{Creature}

    # Constructor typically called by the user.

    function Colony(probability_mutation::Real, 
                    probability_crossover::Real, 
                    probability_immigrant::Real,
                    parameters_alien::Parameters,
                    parameters_min::Parameters,
                    parameters_max::Parameters, 
                    parameters_constrained::Vector{Tuple{UInt8,UInt8}}, 
                    significant_figures::UInt8)
        
        # Bound the probability inputs.
        if probability_mutation < 1.0e-6
            probability_mutation = 1.0e-6
        end
        if probability_mutation > 0.999999
            probability_mutation = 0.999999
        end
        if probability_crossover < 1.0e-6
            probability_crossover = 1.0e-6
        end
        if probability_crossover > 0.999999
            probability_crossover = 0.999999
        end
        if probability_immigrant < 1.0e-6
            probability_immigrant = 1.0e-6
        end
        if probability_immigrant > 0.999999
            probability_immigrant = 0.999999
        end
        if significant_figures < 1
            significant_figures = UInt8(1)
        end
        if significant_figures > 8
            significant_figures = UInt8(8)
        end
        
        # Create the elite male and female creatures.
        if parameters_alien == nothing
            elite1 = procreate(parameters_min, parameters_max, 
                               parameters_constrained, significant_figures)
            elite2 = procreate(parameters_min, parameters_max, 
                               parameters_constrained, significant_figures)
            while elite1.sex == elite2.sex
                elite2 = procreate(parameters_min, parameters_max, 
                                   parameters_constrained, significant_figures)
            end
            if isMale(elite1.sex)
                elite_♂ = elite1
                elite_♀ = elite2
            else
                elite_♂ = elite2
                elite_♀ = elite1
            end
        else
            elite_♂ = alien(parameters_alien, parameters_min, parameters_max,
                            parameters_constrained, Sex(male), significant_figures)
            elite_♀ = alien(parameters_alien, parameters_min, parameters_max,
                            parameters_constrained, Sex(female), significant_figures)
        end
                        
        # Determine the population size.
        # Formula for estimating population size is from D. Goldberg (2002).
        alphabet   = 2          # possible expressions: dominant and recessive
        schemata   = significant_figures  # length of prominant gene sequences
        pop_size   = log(elite_♂.DNA.genes) + schemata * log(alphabet) * alphabet^schemata 
        population = UInt16(min(ceil(pop_size), typemax(UInt16)))

        # Determine probabalistic number of generations required to reach convergence.
        # Formula for estimating convergence is from D. Goldberg (2002).
        combatants  = UInt8(max(population ÷ 50, 3))
        converge_at = sqrt(elite.DNA.genes) * log(population - combatants)
        generation  = PF.MInteger(1)
        generations = UInt16(ceil(converge_at))
       
        # Procreate the initial population of adults.
        adults    = Vector{Creature}(undef, population)
        adults[1] = elite_♂
        adults[2] = elite_♀
        for i in 3:population
            adults[i] = procreate(parameters_min, parameters_max,
                                  parameters_constrained, significant_figures)
        end

        # Determine the number of males and females in the population.
        males   = MInteger(1)
        females = MInteger(1)
        end
        for i in 3:population
            adult = adults[i]
            if isMale(adult.sex)
                men = PF.get(males)
                PF.set!(males, men+1)
            else
                women = PF.get(females)
                PF.set!(females, women+1)
            end
        end

        # Create the initial population of children.
        children = Vector{Creature}(undef, population)
        
        new(probability_mutation, probability_crossover, probability_immigrant, 
            parameters_min, parameters_max, parameters_constrained,
            significant_figures, population, generations, combatants, generation,  
            males, females, elite_♂, elite_♀, adults, children)
    end
    
    # Constructor used by JSON, etc.
    
    function Colony(probability_mutation::Real,
                    probability_crossover::Real,
                    probability_immigrant::Real,
                    parameters_min::Parameters,
                    parameters_max::Parameters,
                    parameters_constrained::Vector{Tuple{UInt8,UInt8}},
                    significant_figures::UInt8,
                    population::UInt16,
                    generations::UInt16,
                    combatants::UInt8,
                    generation::PF.MInteger,
                    males::PF.MInteger,
                    females::PF.MInteger,
                    elite_♂::Creature,
                    elite_♀::Creature,
                    adults::Vector{Creature},
                    children::Vector{Creature})
        
        new(probability_mutation, probability_crossover, probability_immigrant, 
            parameters_min, parameters_max, parameters_constrained,
            significant_figures, population, generations, combatants, generation,  
            males, females, elite_♂, elite_♀, adults, children)
    end
end # Colony

# internal methods

function _tournamentPlay(colony::Colony)::Tuple{Creature, Creature}
    MyParameters  = typeof(colony.parameters_min)
    contestants_♂ = Vector{Creature}(undef, colony.combatants)
    contestants_♀ = Vector{Creature}(undef, colony.combatants)
    contestant    = 1
        
    # If required, add an immigrant pair into the population.
    if colony.probability_immigrant > rand()
        contestants_♂[contestant] = Creature(colony.parameters_min, 
                                             colony.parameters_max, 
                                             colony.parameters_constrained,
                                             Sex(male),
                                             colony.significantfigures)
        contestants_♀[contestant] = Creature(colony.parameters_min, 
                                             colony.parameters_max, 
                                             colony.parameters_constrained,
                                             Sex(female),
                                             colony.significantfigures)
        contestant = 2
        # Assess their fitness.
        
        ...
        
    end
    
    # Determine the remaining contestants for mating.
    for combatant in contestant:colony.combatants
        combatant1 = colony.adults[rand(1:colony.population)]
        combatant2 = colony.adults[rand(1:colony.population)]
        attempts   = 0
        while combatant1.sex == combatant2.sex
            attempts = attempts + 1
            if attempts == 25
                # This is a safety valve.  It should not occur in practice.
                msg = "After 25 attempts, a male/female pair for mating\n"
                msg = string(msg, "could not be found in the population of adults.\n")
                msg = string(msg, "The population is trending towards all ")
                msg = string(msg, toString(combatant1.sex), "s.")
                error(msg)
            end
            combatant2 = colony.adults[rand(1:colony.population)]
        end
        if isMale(combatant1.sex)
            contestants_♂[combatant] = combatant1
            contestants_♀[combatant] = combatant2
        else
            contestants_♂[combatant] = combatant2
            contestants_♀[combatant] = combatant1
        end
    end
    
    # Find the most fit male and female for mating.
    mostfit_♂ = contestants_♂[1]
    mostfit_♀ = contestants_♀[1]
    for combatant in 2:colony.combatants
        contestant_♂ = contestants_♂[combatant]
        if contestant_♂.fitness > mostfit_♂.fitness
            mostfit_♂ = contestant_♂
        end
        contestant_♀ = contestants_♀[combatant]
        if contestant_♀.fitness > mostfit_♀.fitness
            mostfit_♀ = contestant_♀
        end
    end
    
    return (mostfit_♂, mostfit_♀)
end # _tournamentPlay

function _mate!(colony::Colony)
    # Elite creatures from current generation live on into the next generation.
    colony.children[colony.population-1] = colony.elite_♂
    colony.children[colony.population]   = colony.elite_♀

    # Mate the population.
    for i in 1:colony.population-2
        (parent_♂, parent_♀) = _tournamentPlay(colony)
        child = conceive(parent_♂, parent_♀, 
                         colony.parameters_constrained,
                         colony.probability_mutation,
                         colony.probability_crossover)
        colony.children[i] = child
        # Ensure there are no clones, i.e., that there are no identical twins.
        for j in 1:i-1
            if child == colony.children[j]
                # Identical twins are not permitted within a generation.
                (parent_♂, parent_♀) = _tournamentPlay(colony)
                new_child = conceive(parent_♂, parent_♀,
                                     colony.parameters_constrained,
                                     colony.probability_mutation,
                                     colony.probability_crossover)
                colony.children[i] = new_child
                break
            end
        end
    end

    # Determine the fitness for each child born into the colony.
    for i in 1:colony.population-2
        child = colony.children[i]
        my_model = MyModel(child.parameters, colony.my_data)
        set!(my_model, child.parameters)
        fitness = _evaluate(my_model)
        PF.set!(child.fitness, fitness)
        colony.children[i] = child
    end

    # Find the elite male and female creatures in the next population.
    at_♂ = 1
    at_♀ = 1
    for i in 1:population
        child = colony.children[i]
        if isMale(child.sex) && child.fitness > elite_♂.fitness
            elite_♂ = child
            at_♂    = i
        end
        if isFemale(child.sex) && child.fitness > elite_♀.fitness
            elite_♀ = child
            at_♀    = i
        end
    end
    colony.children[at_♂] = colony.children[1]
    colony.children[at_♀] = colony.children[2]
    colony.children[1] = elite_♂
    colony.children[2] = elite_♀

    return nothing
end # _mate!

# Objective function

function _objfn(response_exp::PF.ArrayOfPhysicalScalars,
                response_mod::PF.ArrayOfPhysicalScalars)::Float64

    if response_exp.array.len == response_mod.array.len
        N = response_exp.array.len
    else
        error("Lengths of model and experimental response vectors must equal.")
    end
    if response_exp.units ≠ response_mod.units
        error("Physical units must equal for experiment and model responses.")
    end
    
    # Goal is to maximize an objective function => 1 / minimize the error.
    res_exp = response_exp.array.vec
    res_mod = response_mod.array.vec
    objfn   = (N / StatsBase.L1dist(res_exp, res_mod) +         # 1 / L₁ norm
               sqrt(N) / StatsBase.L2dist(res_exp, res_mod) +   # 1 / L₂ norm
               1 / StatsBase.Linfdist(res_exp, res_mod))        # 1 / L∞ norm

    return objfn
end # _objfn
    
function _evaluate(model::TheModel)::Real

    # Populate the field model.data.response_mod.
    solve!(model)

    data_points = 0
    for exp in 1:model.data.experiments
        data_points += (model.data.data_pairs[exp] *
                        model.data.data_points[exp])
    end

    fitness = 0.0
    for exp in 1:model.data.experiments
        ratio = model.data.data_points[exp] / data_points
        for pair in 1:model.data.data_pairs[exp]
            ϕ = _objfn(model.data.response_exp[exp][pair],
                       model.data.response_mod[exp][pair])
            fitness += ratio * ϕ
        end
    end

    return fitness
end # _evaluate





# exported methods

function advance!(colony::Colony)
    PF.set!(colony.generation, PF.get(colony.generation)+1)
    _mate!(colony)

    # Children become the new adults.
    for i in 1:colony.population
        colony.adults[i] = copy(colony.children[i])
    end

    # Find the elite adult in this next generation.
    elite = colony.adults[1]
    at_adult = 1
    for i in 2:colony.population
        adult = colony.adults[i]
        if adult.fitness > elite.fitness
            elite = adult
            at_adult = i
        end
    end
    set!(colony.elite, parameters(elite))
    PF.set!(colony.elite.fitness, PF.get(elite.fitness))
    
    colony.adults[at_adult] = colony.adults[1]
    colony.adults[1] = elite
    for chromosome in 1:colony.elite.DNA.chromosomes
        colony.elite.DNA.genotypes[chromosome] = elite.DNA.genotypes[chromosome]
    end

    return nothing
end # advance!

function report(colony::Colony)::String
    g = PF.toString(colony.generation)
    p = string(colony.population)
    s = string("Fitness statistics for generation ", g)
    s = string(s, " with a population size of ", p)
    s = string(s, ":\n")
    fitness = PF.get(colony.elite.fitness)
    if fitness ≥ 0.0
        s = string(s, "   optimum fitness  ", PF.toString(fitness))
    else
        s = string(s, "   optimum fitness ", PF.toString(fitness))
    end
    s = string(s, ",\n")
    fitness_vec = Vector{Float64}(undef, colony.population)
    for i in 1:colony.population
        adult = colony.adults[i]
        fitness_vec[i] = get(adult.fitness)
    end
    stat_median = Statistics.median(fitness_vec)
    if stat_median ≥ 0.0
        s = string(s, "   median           ", PF.toString(stat_median))
    else
        s = string(s, "   median          ", PF.toString(stat_median))
    end
    s = string(s, ",\n")
    stat_mean = Statistics.mean(fitness_vec)
    if stat_mean ≥ 0.0
        s = string(s, "   arithmetic mean  ", PF.toString(stat_mean))
    else
        s = string(s, "   arithmetic mean ", PF.toString(stat_mean))
    end
    s = string(s, ",\n")
    stat_std = Statistics.std(fitness_vec)
    if stat_std ≥ 0.0
        s = string(s, "   std deviation    ", PF.toString(stat_std))
    else
        s = string(s, "   std deviation   ", PF.toString(stat_std))
    end
    s = string(s, ",\n")
    stat_skewness = StatsBase.skewness(fitness_vec)
    if stat_skewness ≥ 0.0
        s = string(s, "   skewness         ", PF.toString(stat_skewness))
    else
        s = string(s, "   skewness        ", PF.toString(stat_skewness))
    end
    s = string(s, ",\n")
    stat_kurtosis = StatsBase.kurtosis(fitness_vec)
    if stat_kurtosis ≥ 0.0
        s = string(s, "   excess kurtosis  ", PF.toString(stat_kurtosis))
    else
        s = string(s, "   excess kurtosis ", PF.toString(stat_kurtosis))
    end
    s = string(s, ".\n\n")
    if colony.generation == colony.generations
        my_model = TheModel(colony.my_parameters, colony.my_data)
        set!(my_model, parameters(colony.elite))
        corr_coef = _corr_coef(my_model)
        
        s = string(s, "To aid in assessing goodness of fit, ")
        s = string(s, "a suite of correlation coefficients")
        s = string(s, "\n")
        s = string(s, "between experimental response and model prediction ")
        s = string(s, "are provided")
        s = string(s, ".\n")
        s = string(s, "   Pearson's linear correlation coefficient")
        s = string(s, ":\n")
        s = string(s, "      r = ", PF.toString(corr_coef[1]), ",\n")
        s = string(s, "   Spearman's monotonic correlation coefficient")
        s = string(s, ":\n")
        s = string(s, "      ρ = ", PF.toString(corr_coef[2]), ",\n")
        s = string(s, "   Kendall's monotonic correlation coefficient")
        s = string(s, ":\n")
        s = string(s, "      τ = ", PF.toString(corr_coef[3]), ",\n")
        s = string(s, "   and Chatterjee's nonlinear correlation coefficient")
        s = string(s, ":\n")
        s = string(s, "      ξ = ", PF.toString(corr_coef[4]), ".\n\n")
    end
    s = string(s, "The genome from the most fit creature")
    s = string(s, ":\n")
    s = string(s, toBinaryString(colony.elite.DNA))
    s = string(s, "\n\n")
    s = string(s, "Lists for [parameter_min, parameter_best, parameter_max]")
    s = string(s, ":\n")
    parameters_best = parameters(colony.elite)
    
    # Get parameter names from the fields of object colony.myparameters.
    N = fieldcount(typeof(colony.my_parameters))
    parameters_names = Vector{String}(undef, N)
    for n in 1:N
        symbol = fieldname(typeof(colony.my_parameters), n)
        parameters_names[n] = chomp(String(symbol))
    end

    for n in 1:N
        if N < 10
            s = string(s, n, ": ", parameters_names[n], " ∈ ")
        else
            if n < 10
                s = string(s, n, ":  ", parameters_names[n], " ∈ ")
            else
                s = string(s, n, ": ", parameters_names[n], " ∈ ")
            end
        end
        s = string(s, "[", PF.toString(PF.get(colony.parameters_min.values[n])), ", ",
            PF.toString(PF.get(parameters_best.values[n])), ", ",
            PF.toString(PF.get(colony.parameters_max.values[n])), "] ",
            PF.toString(colony.parameters_min.units[n]), "\n")
        if n == N
            s = string(s, "\n")
        end
    end
    s = string(s, "Values for best parameter ± error, where a RMSE ")
    s = string(s, "was computed wrt best values.")
    s = string(s, "\n")
    s = string(s, "Data were the parameters from all ", p, " adults living ")
    s = string(s, "in generation ", g)
    s = string(s, ".\n")
    err = _stdDevElite(colony)
    
    for n in 1:N
        if N < 10
            s = string(s, n, ": ", parameters_names[n], " = ")
        else
            if n < 10
                s = string(s, n, ":  ", parameters_names[n], " = ")
            else
                s = string(s, n, ": ", parameters_names[n], " = ")
            end
        end
        s = string(s, PF.toString(PF.get(parameters_best[n])), " ± ",
            PF.toString(err[n]), "\n")
    end
    s = string(s, "\n")
    return s
end # report

# Methods for storing and retrieving a Colony to and from a file.

function toFile(colony::Colony, json_stream::IOStream)
    if isopen(json_stream)
        (path, dotType) = splitext(string(typeof(colony)))
        type = ""
        for i in 2:length(dotType)
            type = string(type, dotType[i])
        end
        PF.toFile(type, json_stream)
        
        toFile(colony.parameters, json_stream)    ????
        
        N = fieldcount(typeof(model.θ))
        θ = PF.VectorOfPhysicalScalars(N)
        for n in 1:N
            symbol = fieldname(typeof(model.θ), n)
            θ[n]   = getfield(model.θ, symbol)
        end
        
        toFile(colony.data, json_stream)
        PF.toFile(colony.probability_mutation, json_stream)
        PF.toFile(colony.probability_crossover, json_stream)
        PF.toFile(colony.probability_immigrant, json_stream)
        PF.toFile(colony.parameters_min, json_stream)
        PF.toFile(colony.parameters_max, json_stream)
        len = length(parameters_constrained)
        PF.toFile(len, json_stream)
        for i in 1:len
            (intL, intR) = parameters_constrained[i]
            PF.toFile(intL, json_stream)
            PF.toFile(intR, json_stream)
        end
        PF.toFile(colony.significant_figures, json_stream)
        PF.toFile(colony.population, json_stream)
        PF.toFile(colony.generations, json_stream)
        toFile(colony.elite, json_stream)
        for child in 1:population
            toFile(colony.children[child], json_stream)
        end
        for adult in 1:population
            toFile(colony.adults[adult], json_steam)
        end
    else
        error("The supplied JSON stream is not open.")
    end
    return nothing
end

function fromFile(::Type{Colony}, json_stream::IOStream)::Colony
    if isopen(json_stream)
        type = PF.fromFile(String, json_stream)
        if type ≠ "Colony"
            error("Unknown type. Cannot be parsed from file.")
        end
    else
        error("The supplied JSON stream is not open.")
    end
    parameters = fromFile(MyParameters, json_stream)
    data       = fromFile(TheData, json_stream)
    probability_mutation  = PF.fromFile(Float64, json_stream)
    probability_crossover = PF.fromFile(Float64, json_stream)
    probability_immigrant = PF.fromFile(Float64, json_stream)
    parameters_min = PF.fromFile(PF.VectorOfPhysicalScalars, json_stream)
    parameters_max = PF.fromFile(PF.VectorOfPhysicalScalars, json_stream)
    len = PF.fromFile(Int, json_stream)
    parameters_constrained = Vector{Tuple{UInt8,UInt8}}(undef, len)
    for i in 1:len
        intL = PF.fromFile(UInt8, json_stream)
        intR = PF.fromFile(UInt8, json_stream)
        parameters_constrained[i] = (intL, intR)
    end
    significant_figures = PF.fromFile(UInt8, json_stream)
    population  = PF.fromFile(UInt16, json_stream)
    generations = PF.fromFile(UInt16, json_stream)
    elite = fromFile(Creature, json_stream)
    generation = PF.fromFile(PF.MInteger, json_stream)
    children = Vector{Creature}(undef, population)
    for child in 1:population
        children[child] = fromFile(Creature, json_stream)
    end
    adults = Vector{Creature}(undef, population)
    for adult in 1:population
        adults[adult] = fromFile(Creature, json_stream)
    end
    return Colony(parameters, data,
                  probability_mutation, probability_crossover, probability_immigrant, 
                  parameters_min, parameters_max, parameters_constrained,
                  significant_figures, population, generations, elite, generation, 
                  children, adults)
end
