"""
A creature has the genetic material of a genome, plus a means for its origin. A creature (an object) has its genetic material assigned to it in one of three ways:
1. procreation (i.e., random, i.e., markovian),
2. alien       (i.e., divinely assigned) or
3. conceived   (i.e., evolving from two parents).
The first generation of a colony is procreated, with a possible exception that their may be an alien (an Adam) assignment. After that, all creatures are created through conception, with the possibility of immigrants entering into the mating process, which are also procreated.

To simplify this help, we use the alias
```julia
import
    PhysicalFields as PF
```

# Type Creature

```julia
struct Creature
    # physical fields managed by the genetic algorithm
    parameters::Parameters
    fitness::PF.MReal
    # biologic fields that describe a creature
    sex::Sex
    DNA::Genome
end
```
where
1. *parameters* is an instance of a type that extends abstract type *Parameters*.
2. *fitness* is a measure of goodness of fit. It is mutable because its value is unknown at the creature's birth. *fitness* is a value returned from an user defined objective function, e.g.,
> `my_creature.fitness = myFitness(my_parameters::MyParameters, my_model::MyModel)::MReal` 
where MyParameters <: Parameters and MyModel <: Model. Typically, myFitness is built from the functions supplied in file Functions.jl.
3. *sex* is the sex of a creature, i.e., either male or female.
4. *DNA* holds the genetic information that makes each creature unique.

## Constructors

### Internal constructors

```julia
creature = Creature(parameters_min::Parameters,
                    parameters_max::Parameters,
                    parameters_constrained::Vector{Tuple{UInt8,UInt8}}, 
                    sex::Sex,
                    significant_figures::UInt8)
```
```julia
creature = Creature(parameters::Parameters, 
                    fitness::PF.MReal, 
                    sex::Sex, 
                    DNA::Genome)
```
where
1. *parameters_min* is a data structure that implements abstract type *Parameters*, which contains the minimum scalar values for each phenotype (parameter) in a model being parameterized, i.e., θₘᵢₙ[i].
2. *parameters_max* is a data structure that implements abstract type *Parameters*, which contains the maximum scalar values for each phenotype (parameter) in a model being parameterized, i.e., θₘₐₓ[i].
3. *parameters_constrained* is a vector of tuples [(l,r), …] imposing constraints of θ[l] < θ[r], i.e., they are tuples containing two vector indices. If there are no such constraints for your model, then send 
> `parameters_constrained = nothing`.
4. *sex* specifies the sex of a creature, either male or female.
5. *significant_figures* specifies the number of digits in accuracy sought by a solution for the model's parameters.

#### **NOTE**: 

If a `parameters_min[i] ≈ parameters_max[i]`, then the phenotype being represented by the chromosome at index i in the genome will be taken to be constant, fixed to the value of this collapsed range.

### External constructors

1. Constructor
```julia
creature = procreate(parameters_min::Parameters,
                     parameters_max::Parameters, 
                     parameters_constrained::Vector{Tuple{UInt8,UInt8}}, 
                     significant_figures::UInt8)
```
returns a *creature* of type *Creature* whose parameters are assigned at random. Its arguments are discussed above.
2. Constructor
```julia
creature = alien(parameters_alien::Parameters,
                 parameters_min::Parameters,
                 parameters_max::Parameters,
                 parameters_constrained::Vector{Tuple{UInt8,UInt8}},
                 sex::Sex,
                 significant_figures::UInt8)
```
returns a *creature* of type *Creature* and Sex *sex*, whose parameters are assigned by the user via vector `parameters_alien`. Its other arguments are as discussed above.
3. Constructor
```julia
creature = conceive(parent_♂::Creature, 
                    parent_♀::Creature,
                    parameters_constrained::Vector{Tuple{UInt8,UInt8}},
                    probability_mutation::Real,
                    probability_crossover::Real)
```
returns a *creature* of type *Creature* whose parameters arise from a mating between two parents, viz., male `parent_♂` and female `parent_♀`, thereby creating a child whose sex is assigned randomly. Here `probability_mutation` specifies the probability of a gene mutating at conception. This is typically quite small. While `probability_crossover` specifies the probability of a parents' chromosomes splitting and pairing at conception. This is typically quite large. Hence, the child will share genes from both of its parents. Argument `parameters_constrained` is as discussed above.

## Operators and methods

Associated methods include:
    `==`, `≠`, `procreate`, `alien`, `conceive`, `copy`, `toBinaryString`, `toString`, `toFile` and `fromFile`.
"""
struct Creature
    # fields managed by the genetic algorithm
    parameters::Parameters
    fitness::PF.MReal
    # fields that describe a creature
    sex::Sex
    DNA::Genome

    # Internal constructors
    
    function Creature(parameters::Parameters, 
                      fitness::PF.MReal, 
                      sex::Sex, 
                      DNA::Genome)
        # verify input
        if supertype(typeof(parameters)) ≠ Parameters
            error("The parameters supertype must be abstract type Parameters.")
        end
        
        # Setting fitness to -0.0 implies that the creature's fitness has not yet been calculated.
        set!(fitness, -0.0)
        
        new(parameters, fitness, sex, DNA)::Creature
    end

    function Creature(parameters_min::Parameters, 
                      parameters_max::Parameters, 
                      parameters_constrained::Vector{Tuple{UInt8,UInt8}},
                      significant_figures::UInt8)
        # verify inputs
        if supertype(typeof(parameters_min)) ≠ Parameters
            error("The parameters_min supertype must be abstract type Parameters.")
        end
        if supertype(typeof(parameters_max)) ≠ Parameters
            error("The parameters_max supertype must be abstract type Parameters.")
        end
        
        # Create an instance of MyParameters to hold the creature's model parameters.
        parameters = copy(parameters_min)
        
        # Setting fitness to -0.0 implies that the creature's fitness has not yet been calculated.
        fitness = PF.MReal(-0.0)
        
        # Sex of the creature is selected randomly with 50:50 odds.
        if rand() < 0.5
            sex = Sex(male)
        else
            sex = Sex(female)
        end
        
        # Construct the biologic data pertaining to a creature.
        DNA = Genome(parameters_min, parameters_max,
                     parameters_constrained, significant_figures)
                     
        # Establish the model's constants that associate with this creature.
        N = length(parameters_min)
        for n in 1:N
            chromosome = DNA.genotypes[n]
            value = get_parameter_value(chromosome)
            set_parameter_value!(parameters, value, n)
        end
        
        new(parameters, fitness, sex, DNA)
    end

    function Creature(parameters_min::Parameters, 
                      parameters_max::Parameters, 
                      parameters_constrained::Vector{Tuple{UInt8,UInt8}},
                      sex::Sex,
                      significant_figures::UInt8)
        # verify inputs
        if supertype(typeof(parameters_min)) ≠ Parameters
            error("The parameters_min supertype must be abstract type Parameters.")
        end
        if supertype(typeof(parameters_max)) ≠ Parameters
            error("The parameters_max supertype must be abstract type Parameters.")
        end
        
        # Create an instance of MyParameters to hold the creature's model parameters.
        parameters = copy(parameters_min)
        
        # Setting fitness to -0.0 implies that the creature's fitness has not yet been calculated.
        fitness = PF.MReal(-0.0)
        
        # Construct the biologic data pertaining to a creature.
        DNA = Genome(parameters_min, parameters_max,
                     parameters_constrained, significant_figures)
                     
        # Establish the model's constants that associate with this creature.
        N = length(parameters_min)
        for n in 1:N
            chromosome = DNA.genotypes[n]
            value = get_parameter_value(chromosome)
            set_parameter_value!(parameters, value, n)
        end
        
        new(parameters, fitness, sex, DNA)
    end
end # Creature

# external constructors

function procreate(parameters_min::Parameters,     
                   parameters_max::Parameters, 
                   parameters_constrained::Vector{Tuple{UInt8,UInt8}}, 
                   significant_figures::UInt8)::Creature

    creature = Creature(parameters_min, parameters_max,
                        parameters_constrained, significant_figures)
    
    # Ensure that the constraints are satisfied.
    if parameters_constrained ≠ nothing
        pL = UInt8(0)
        pR = UInt8(0)                
        constraints = length(parameters_constrained)
        recreate    = false
        for constraint in 1:constraints
            (pL, pR) = parameters_constrained[constraint]
            parameterL = get_parameter_value(creature.parameters, pL)
            parameterR = get_parameter_value(creature.parameters, pR)
            if parameterL ≈ parameterR || parameterL > parameterR
                recreate = true
                break
            end
        end
        recreations = 0
        while recreate
            recreate    = false
            recreations = recreations + 1
            if recreations == 25
                # This is a safety valve.  It should not occur in practice.
                msg = "After 25 attempts, a set of parameters θ[i]\n"
                msg = string(msg, "   (bound to intervals θₘᵢₙ[i] ≤ θ[i] ≤ θₘₐₓ[i],\n")
                msg = string(msg, "    plus constrained so θ[", PF.toString(pL), "]")
                msg = string(msg, " < θ[", PF.toString(pR), "])\n")
                msg = string(msg, "was unable to be acquired through creature procreation.")
                error(msg)
            end
            creature = Creature(parameters_min, parameters_max,
                                parameters_constrained, significant_figures)
            for constraint in 1:constraints
                (pL, pR) = parameters_constrained[constraint]
                parameterL = get_parameter_value(creature.parameters, pL)
                parameterR = get_parameter_value(creature.parameters, pR)
                if parameterL ≈ parameterR || parameterL > parameterR
                    recreate = true
                    break
                end
            end
        end
    end

    return creature
end # procreate

function alien(parameters_alien::Parameters,
               parameters_min::Parameters,
               parameters_max::Parameters, 
               parameters_constrained::Vector{Tuple{UInt8,UInt8}}, 
               sex::Sex,
               significant_figures::UInt8)::Creature
        
    creature = Creature(parameters_min, parameters_max,
                        parameters_constrained, sex, significant_figures)
                            
    # Assign the alien's DNA to that of the creatures.
    if parameters_alien ≠ nothing
        N = length(creature.parameters_min)
        for n in 1:N
            if get_parameter_units(parameters_alien, n) == get_parameter_units(parameters_min, n)
                value = get_parameter_value(parameters_alien, n)
                set_parameter_value!(creature.parameters, value, n)
            else
                msg = "The physical units of alien parameter "
                msg = string(msg, PF.toString(n), ", i.e., ")
                msg = string(msg, PF.toString(get_parameter_units(parameters_alien, n)))
                msg = string(msg, "did not match those of the creature's, viz. ")
                msg = string(msg, PF.toString(get_parameter_units(parameters_min, n)), ".")
                error(msg)
            end
        end
    end
    
    # Ensure that the alien's parameters obey their constraints.
    if parameters_constrained ≠ nothing
        constrained = length(parameters_constrained)
        for constraint in 1:constrained
            (pL, pR) = parameters_constrained[constraint]
            parameterL = get_parameter_value(creature.parameters, pL)
            parameterR = get_parameter_value(creature.parameters, pR)
            if parameterL ≈ parameterR || parameterL > parameterR
                msg = "The assigned alien parameters θ[i] violate constraint "
                msg = string(msg, "θ[", PF.toString(pL), "] < ")
                msg = string(msg, "θ[", PF.toString(pR), "].")
                error(msg)
            end
        end
    end

    return creature
end # alien

function conceive(parent_♂::Creature, 
                  parent_♀::Creature,
                  parameters_constrained::Vector{Tuple{UInt8,UInt8}},
                  probability_mutation::Real,
                  probability_crossover::Real)::Creature
    # verify input
    if isMale(parent_♀) || isFemale(parent_♂)
        error("Sex of the parents were incompatible to conceive a child.")
    end
    
    # Create the child.
    child_parameters = copy(parent_♂.parameters)
    child_fitness = PF.MReal(-0.0)
    if rand() < 0.5
        child_sex = Sex(male)
    else
        child_sex = Sex(female)
    end
    child_DNA = crossover(parent_♂.DNA, parent_♀.DNA, child_sex,
                          probability_mutation, probability_crossover)
    child = Creature(child_parameters, child_fitness, child_sex, child_DNA)
    # Assign the child's parameters so that they correctly represent the child's DNA.
    N = length(child.parameters)
    for n in 1:N
        chromosome = child.DNA.genotypes[n]
        value = get_parameter_value(chromosome)
        set_parameter_value!(child.parameters, value, n)
    end

    # Ensure that the constraints are satisfied.
    pL = UInt8(0)
    pR = UInt8(0)
    constrained = length(parameters_constrained)
    if constrained > 0
        reconceive = false
        for i in 1:N
            (pL, pR) = parameters_constrained[i]
            parameterL = get_parameter_value(child.parameters, pL)
            parameterR = get_parameter_value(child.parameters, pR)
            if parameterL ≈ parameterR || parameterL > parameterR
                reconceive = true
                break
            end
         end
        reconceptions = 0
        while reconceive
            reconceive     = false
            reconceptions  = reconceptions + 1
            if reconceptions == 25
                # This is a safety valve.  It should not occur in practice.
                msg = "After 25 attempts, a set of parameters θ[i]\n"
                msg = string(msg, "   (bound to intervals θₘᵢₙ[i] ≤ θ[i] ≤ θₘₐₓ[i],\n")
                msg = string(msg, "    plus constrained so θ[", PF.toString(pL), "]")
                msg = string(msg, " < θ[", PF.toString(pR), "])\n")
                msg = string(msg, "was unable to be acquired through creature conception.")
                error(msg)
            end
            child_DNA = crossover(parent_♂.DNA, parent_♀.DNA, child_sex,
                                  probability_mutation, probability_crossover)
            N = length(child_parameters)
            for n in 1:N
                chromosome = child_DNA.genotypes[n]
                value = get_parameter_value(chromosome)
                set_parameter_value!(child_parameters, value, n)
            end
            child = Creature(::Type{MyParameters}, child_parameters, 
                             child_fitness, child_sex, child_DNA)
            for i in 1:length(parameters_constrained)
                (pL, pR) = parameters_constrained[i]
                parameterL = get_parameter_value(child.parameters, pL)
                parameterR = get_parameter_value(child.parameters, pR)
                if parameterL ≈ parameterR || parameterL > parameterR
                    reconceive = true
                    break
                end
            end
        end
    end

    return child
end # conceive

# operators

function Base.:(==)(creature_left::Creature, creature_right::Creature)::Bool
    if creature_left.DNA == creature_right.DNA && creature_left.sex == creature_right.sex
        return true
    else
        return false
    end
end # ==

function Base.:≠(creature_left::Creature, creature_right::Creature)::Bool
    return !(creature_left.DNA == creature_right.DNA)
end # ≠

# methods

function Base.:(copy)(creature::Creature)::Creature
    parameters = copy(creature.parameters)
    fitness    = PF.copy(creature.fitness)
    sex        = copy(creature.sex)
    DNA        = copy(creature.DNA)
    return Creature(parameters, fitness, sex, DNA)
end # copy

function toBinaryString(creature::Creature)::String
    return toBinaryString(creature.DNA)
end # toBinaryString

function toString(creature::Creature)::String
    return toString(creature.DNA)
end # toString

# Methods for storing and retrieving a Creature to and from a file.

function toFile(creature::Creature, json_stream::IOStream)
    if isopen(json_stream)
        (path, dotType) = splitext(string(typeof(creature)))
        path_len = length(path) + 1
        type = ""
        for i in 2:length(dotType)
            type = string(type, dotType[i])
        end
        PF.toFile(type, json_stream)
        toFile(creature.parameters, json_stream)
        PF.toFile(creature.fitness, json_stream)
        toFile(creature.sex, json_stream)
        toFile(creature.DNA, json_stream)
    else
        error("The supplied JSON stream is not open.")
    end
    return nothing
end

function fromFile(::Type{Creature}, json_stream::IOStream)::Creature
    if isopen(json_stream)
        type = PF.fromFile(String, json_stream)
        if !(isequal(type, "Creature"))
            error("Unknown type. Cannot be parsed from file.")
        end
        parameters = fromFile(::Type{MyParameters}, json_stream)
        fitness    = PF.fromFile(PF.MReal, json_stream)
        sex        = fromFile(Sex, json_stream)
        DNA        = fromFile(Genome, json_stream)
    else
        error("The supplied JSON stream is not open.")
    end
    return Creature(parameters, fitness, sex, DNA)
end
