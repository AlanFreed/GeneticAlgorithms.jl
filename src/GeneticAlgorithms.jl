#=
Created on Thr 14 Jun 2024
Updated on Tue 29 Dec 2026
Translated from python (code dated 09/08/2017) with enhancements for Julia.
=#

"""
This Julia module implements a genetic algorithm (GA) that was a translation (with refinements and enhancements) of a Python code written by the author for teaching numerical methods to his students at TAMU. This, in turn, was a translation from a Pascal code that, in turn, was a translation of the author's original GA written in an experimental programming language: Zonnon. The author used his Zonnon code to illustrate the art of writing object-oriented code to his students at SVSU, for which genetic algorithms are well suited. It turns out that genetic algorithms are also well suited for illustrating the power of Julia's multiple dispatch paradigm. A most notable difference is that the Julia implementation is blazingly fast.

From a biologic interpretation, the genetic algorithm implemented here is a colony of creatures that advances their quality of life (fitness) from one generation to the next. Each instance of type *GeneticAlgorithm* is a colony or collection of creatures whose population is sustained from one generation to the next. Mating between male and female creatures occurs through a process known as tournament play, where the most fit contestant from a random selection of contestants is chosen for mating. Typically, each successive generation is more fit than its predecessor, i.e., the colony's quality of life improves with each new generation.

To install this package, download the following packages from their URL address:

```julia
using Pkg
Pkg.add(url = "https://github.com/AlanFreed/PhysicalFields.jl")
Pkg.add(url = "https://github.com/AlanFreed/GeneticAlgorithms.jl")
```

# To create an IO stream for writing out to a file.
#    json_stream = PF.openJSONWriter(my_dir_path::String, my_file_name::String)::IOStream
# To create an IO stream for reading in from a file.
#    json_stream = PF.openJSONReader(my_dir_path::String, my_file_name::String)::IOStream
# To close an IO stream.
#    PF.closeJSONStream(json_stream::IOStream)
The following *GeneticAlgorithm* types can be read-from and written-to a json file, viz.

> *Sex*, *Gene*, *Chromosome*, *Genome*, *Creature*, *Colony* and *GeneticAlgorithm*

while the user interfaces with this software by writing code for types:

> *MyData*, *MyParameters*, $MyFitness$ and $MyModel*.

Documentation is available for the module *GeneticAlgorithms* (you are reading it), for the exported types (*Sex$, *Gene*, *Chromosome*, *Genome*, *Creature*, *Colony*, *GeneticAlgorithm*, *MyData*, *MyParameters*, *MyFitness* and *MyModel*), and for the exported constants *male*, *female*, *dominant* and *recessive*. A template is included in the documentation of *MyModel*.

Documentation is also available for a collection of useful functions, e.g., in the writing of one's objective function whereby fitness is determined, viz.: *L₁*, *L₂*, *L∞*, *mean*, *median*, *stdDev*, *skewness*, *excessKurtosis*, *firstMoment*, *secondMoment*, *thirdMoment*, *fourthMoment*, *x_causes_y*, *PearsonCorrCoef*, *SpearmanRankCorrCoef* and *KendallRankCorrCoef*.

Examples are included in the subdirectory /test.

There is a *README.md* Markdown document that accompanies this software, too.

**Note**: An early attempt to *thread* the solver in `_evaluate` lead to bogus results. I leave this for a latter challenge, or maybe someone else can figure out how to do this.
"""
module GeneticAlgorithms

using
    JSON,
    PhysicalFields,
    Statistics,
    StatsBase,
    Xicor

import
    PhysicalFields as PF

export
    # From Functions.jl
    # norms
    L₁,  # L₁(x) = ∥x∥₁ =   ∑ᵢ₌₁ⁿ |xᵢ|    or  L₁(x,y) = ∥x-y∥₁ =   ∑ᵢ₌₁ⁿ |xᵢ-yᵢ|
    L₂,  # L₂(x) = ∥x∥₂ = √(∑ᵢ₌₁ⁿ |xᵢ|²)  or  L₂(x,y) = ∥x-y∥₂ = √(∑ᵢ₌₁ⁿ |xᵢ-yᵢ|²)
    L∞,  # L∞(x) = ∥x∥∞ = maxᵢ₌₁ⁿ |xᵢ|    or  L∞(x,y) = ∥x-y∥∞ = maxᵢ₌₁ⁿ |xᵢ-yᵢ|
    # They obey: 0 ≤ ∥x∥∞ ≤ ∥x∥₂ ≤ ∥x∥₁ ≤ √n ∥x∥₂ ≤ n ∥x∥∞ < ∞
    # statistics
    mean,
    median,
    stdDev,
    variance,
    skewness,
    excessKurtosis,
    # moments
    firstMoment,
    secondMoment,
    thirdMoment,
    fourthMoment,
    # correlation statistics
    x_causes_y,
    PearsonCorrCoef,
    SpearmanRankCorrCoef,
    KendallRankCorrCoef,

    # From Sex.jl
    # constants
    male,
    female,
    # data structure
    Sex,
    # overloaded operators
    ==,
    ≠,
    # overloaded methods
    copy,
    toString,
    toFile,
    fromFile,
    # methods
    isMale,
    isFemale,

    # From Genes.jl
    #constants
    dominant,
    recessive,
    # data structure
    Gene,
    # overloaded operators
    ==,
    ≠,
    # overloaded methods
    get,
    set!,
    copy,
    toBinaryString,
    toFile,
    fromFile,
    # methods
    mutate!,
    isDominant,
    isRecessive,
    
    # from Chromosomes.jl
    # data structure
    Chromosome,
    # overloaded operators
    ==,
    ≠,
    # overloaded methods
    getindex,
    setindex!,
    copy,
    toString,
    toBinaryString,
    toFile,
    fromFile,
    mutate!,
    # methods
    crossover,
    decode,
    encode!,
    get_parameter,
    get_parameter_units,
    get_parameter_value,
    set_parameter_value!,
    
    # from MyParameters.jl
    # abstract type
    Parameters,
    # overloaded methods
    get_parameter,
    get_parameter_units,
    get_parameter_value,
    set_parameter_value!,
    # meta methods
    length,
    get_parameter_symbol,
    get_parameter_index,
    get_parameter_name,
    get_parameters

include("Functions.jl")

include("Sex.jl")

include("Genes.jl")

include("Chromosomes.jl")
    
include("MyParameters.jl")

#=
include("Genomes.jl")

include("Creatures.jl")

include("Colonies.jl")

include("MyData.jl")

include("MyModel.jl")

include("GeneticAlgorithms.jl")
=#

end # GeneticAlgorithms


using
    JSON,
    PhysicalFields,
    Statistics,
    StatsBase,
    Xicor

import
    PhysicalFields as PF

export
    # abstract type
    Parameters,

    # mutable type
    Gene,
    
    # immutable types
    Sex,
    Chromosome,
    Genome,
    Creature,
    Colony,

    # external constructors for type Creature
    procreate,
    alien,
    conceive,

    # algorithm types
    GeneticAlgorithm,
    MyData,
    MyModel,

    # operators:
    # logical arithmetic
    ==, ≠, ≈, <, ≤, >, ≥,
    # unary arithmetic
    +, -,
    # binary arithmetic
    +, -, *, ÷, %, /, ^,
    
    # Vector norms can have either 1 or 2 arguments.
    L₁,  # L₁(x) = ∥x∥₁ =   ∑ᵢ₌₁ⁿ |xᵢ|    or  L₁(x,y) = ∥x-y∥₁ =   ∑ᵢ₌₁ⁿ |xᵢ-yᵢ|
    L₂,  # L₂(x) = ∥x∥₂ = √(∑ᵢ₌₁ⁿ |xᵢ|²)  or  L₂(x,y) = ∥x-y∥₂ = √(∑ᵢ₌₁ⁿ |xᵢ-yᵢ|²)
    L∞,  # L∞(x) = ∥x∥∞ = maxᵢ₌₁ⁿ |xᵢ|    or  L∞(x,y) = ∥x-y∥∞ = maxᵢ₌₁ⁿ |xᵢ-yᵢ|
    # They obey: 0 ≤ ∥x∥∞ ≤ ∥x∥₂ ≤ ∥x∥₁ ≤ √n ∥x∥₂ ≤ n ∥x∥∞ < ∞
    
    # Some prebuilt objective functions that one can choose from:
    L₁ObjFn,       # ∥Y-y∥₁/∥Y∥₁, Y and y are responses: experimental vs model, respectively.
    L₂ObjFn,       # ∥Y-y∥₂/∥Y∥₂, Y and y are responses: experimental vs model, respectively.
    L∞ObjFn,       # ∥Y-y∥∞/∥Y∥∞, Y and y are responses: experimental vs model, respectively.
    L₁ObjPowerFn,  # ∥xY-xy∥₁/∥xY∥₁, x is control, Y and y are responses.
    L₂ObjPowerFn,  # ∥xY-xy∥₂/∥xY∥₂, x is control, Y and y are responses.
    L∞ObjPowerFn,  # ∥xY-xy∥∞/∥xY∥∞, x is control, Y and y are responses.
    
    # Sample statistics; one argument:
    mean,
    median,
    stdDev,
    skewness,
    excessKurtosis,
    # Sample statistics; two arguments, e.g., experimental response vs. model prediction:
    x_causes_y,
    PearsonCorrCoef,
    SpearmanRankCorrCoef,
    KendallRankCorrCoef,
    
    # Higher-level methods.
    run!,
    advance!,
    solve,
    report,

    # Methods for handling the mutable type, Gene.
    get,
    set!,

    getindex,  # Enables alias notation: value = vector[index] for vectors of type Vector.
    setindex!, # Enables alias notation: vector[index] = value for vectors of type Vector.
    
    # The following methods do NOT have an alias vector-like notation.
    length,
    # Retrieve a parameter at a specified name or location, or a vector of all parameters.
    get_parameter,
    get_parameters,
    # Retrieving parameter information:
    get_parameter_index,
    get_parameter_symbol,
    get_parameter_name,
    get_parameter_units,
    get_parameter_value,
    # and asigning a parameter's value at a specified name or location:
    set_parameter_value!,
    
    # basic methods
    copy,
    toString,
    toBinaryString,
    toFile,
    fromFile,

    # genetics methods
    isDominant,
    isRecessive,
    isMale,
    isFemale,
    mutate!,
    decode,
    encode!,
    crossover,

    # genetics constants
    dominant,
    recessive,
    male,
    female

# Files prefaced with *My* require some code that an user must supply.

include("Functions.jl")

include("Sex.jl")

include("Genes.jl")

include("Chromosomes.jl")

include("MyParameters.jl")

include("Genomes.jl")

include("Creatures.jl")

include("Colonies.jl")

include("MyData.jl")

include("MyModel.jl")

include("GeneticAlgorithms.jl")

end # module GeneticAlgorithms
