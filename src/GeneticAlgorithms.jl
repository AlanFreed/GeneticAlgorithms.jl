# Here resides the driver for our genetic algorithm.

"""
Genetic algorithms are procedures whereby one can parameterize a model against data. Genetic algorithms are probabolistic, in contrast with gradient methods which are deterministic.

To simplify this help, we use the alias
```Julia
import
    PhysicalFields as PF
```

# GeneticAlgorithm

```Julia
struct GeneticAlgorithm
    colony::Colony
end
```
where a `colony` is a population of creatures that evolves from one generation to the next.

## Constructor

```Julia
ga = GeneticAlgorithm(colony)
```

## Method

```Julia
run!(ga::GeneticAlgorithm; verbose::Bool = true)
```
Function `run!` calls a solver for genetic algorithm `ga` whose population size and number of generations to advance through are determined internally. A report is written to file for the user to read. If `verbose` is `true`, the default, then the report only contains information pertaining to the initial and final generations; otherwise, information is written into the report for each generation traversed.


### Persistence

To open or close an IOStream attached to a JSON file, call
```julia
json_stream = PF.openJSONWriter(<my_dir_path>, <my_file_name.json>)
```
> which opens a `json_stream` of type *IOStream* for a file `<my_file_name.json>` located in directory `<my_dir_path>`, both of which are strings, while
```julia
PF.closeJSONStream(json_stream)
```
> flushes the buffer and closes this `json_stream`.

To write or read an instance of type *GeneticAlgorithm* to or from a JSON file, call
```julia
toFile(geneticAlgorithm, json_stream)
```
> which writes a geneticAlgorithm of type *GeneticAlgorithm* to the JSON file attached to a `json_stream` of type *IOStream*, while
```julia
geneticAlgorithm = fromFile(GeneticAlgorithm, json_stream)
```
> reads a geneticAlgorithm of type *GeneticAlgorithm* from the JSON file attached to `json_stream.
"""
struct GeneticAlgorithm
    colony::Colony

    # constructor

    function GeneticAlgorithm(colony::Colony)
        new(colony)
    end
end # GeneticAlgorithm

# Methods for storing and retrieving a GeneticAlgorithm to and from a file.

function toFile(genetic_algorithm::GeneticAlgorithm, json_stream::IOStream)
    if isopen(json_stream)
        (path, dotType) = splitext(string(typeof(genetic_algorithm)))
        type = ""
        for i in 2:length(dotType)
            type = string(type, dotType[i])
        end
        PF.toFile(type, json_stream)
        toFile(genetic_algorithm.colony, json_stream)
    else
        error("The supplied JSON stream is not open.")
    end
    return nothing
end

function fromFile(::Type{GeneticAlgorithm}, json_stream::IOStream)::GeneticAlgorithm
    if isopen(json_stream)
        type = PF.fromFile(String, json_stream)
        if type ≠ "GeneticAlgorithm"
            error("Unknown type. Cannot be parsed from file.")
        end
        colony = fromFile(Colony, json_stream)
    else
        error("The supplied JSON stream is not open.")
    end
    return GeneticAlgorithm(colony)
end

# Script for execution.

function run!(genetic_algorithm::GeneticAlgorithm; verbose::Bool=true)
    print("Each ⋅ represents one generation evolved out of ")
    print(string(genetic_algorithm.colony.generations))
    println(" generations total.")
    print("  ")

    # Open an IO-stream to write to.
    my_dir = string(pwd(), "/files/")
    if !isdir(my_dir)
        mkdir(my_dir)
    end
    my_file = string(my_dir, "ga_report.txt")
    if isfile(my_file)
        my_stream = open(my_file; lock=true, read=false, write=true, 
                         create=false, truncate=true, append=true)
    else
        my_stream = open(my_file; lock=true, read=false, write=true, 
                         create=true, truncate=true, append=true)
    end
    seekstart(my_stream)

    # The first generation.
    s = ""
    g = PF.toString(genetic_algorithm.colony.generation)
    G = string(genetic_algorithm.colony.generations)
    s = string(s, "For generation ", g, " of ", G, ":\n\n")
    s = string(s, report(genetic_algorithm.colony))
    write(my_stream, s)
    flush(my_stream)

    # Run the genetic algorithm.
    for i in 2:genetic_algorithm.colony.generations-1
        print("⋅")
        advance!(genetic_algorithm.colony)
        if verbose
            g = PF.toString(genetic_algorithm.colony.generation)
            s = string("For generation ", g, " of ", G, ":\n\n")
            s = string(s, report(genetic_algorithm.colony))
            write(my_stream, s)
            flush(my_stream)
        end
    end
    println("⋅")
    advance!(genetic_algorithm.colony)
    println("The genetic algorithm has finished.\n")
    g = PF.toString(genetic_algorithm.colony.generation)
    s = string("For generation ", g, " of ", G, ":\n\n")
    s = string(s, report(genetic_algorithm.colony))
    write(my_stream, s)
    flush(my_stream)
    close(my_stream)
    println("See file ", my_file, " for a report.")

    return nothing
end # run!
