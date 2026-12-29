# Admissible gene expressions include:

"""
# dominant

The constant used to designate a dominant gene expression.
```julia
const dominant
```

## For example

```julia
my_dominant_gene = Gene(dominant)
```
"""
const dominant  = true

"""
# recessive

The constant used to designate a recessive gene expression.
```julia
const recessive
```

## For example

```julia
my_recessive_gene = Gene(recessive)
```
"""
const recessive = false

"""
Genes are the lowest level containers of genetic information in a genetic algorithm. Here haploid genes are considered. They have two expressions: dominant (assigned as *true*) and recessive (assigned as *false*).

# Type Gene

```julia
mutable struct Gene
    expression::Bool
end
```
where the *expression* is mutable, i.e., it can be changed/mutated.

## Operators and methods

Those associated with objects of type Gene include:
>   `==`, `≠`, `get`, `set!`, `isDominant`, `isRecessive`, `copy`, `mutate!`, `toBinaryString`, `toFile` and `fromFile`.
"""
mutable struct Gene
    expression::Bool

    # constructors

    function Gene(expression::Bool)
        new(expression)
    end

    function Gene()
        value = rand()  # Returns a random real from the interval [0, 1).
        if value < 0.5
            expression = recessive
        else
            expression = dominant
        end
        new(expression)
    end
end # Gene

# operators

function Base.:(==)(gene_left::Gene, gene_right::Gene)::Bool
    if gene_left.expression == gene_right.expression
        return true
    else
        return false
    end
end # ==

function Base.:(==)(gene::Gene, expression::Bool)::Bool
    if gene.expression == expression
        return true
    else
        return false
    end
end # ==

function Base.:(==)(expression::Bool, gene::Gene)::Bool
    if expression == gene.expression
        return true
    else
        return false
    end
end # ==

function Base.:≠(gene_left::Gene, gene_right::Gene)::Bool
    return !(gene_left == gene_right)
end # ≠

function Base.:≠(gene::Gene, expression::Bool)::Bool
    return !(gene == expression)
end # ≠

function Base.:≠(expression::Bool, gene::Gene)::Bool
    return !(expression == gene)
end # ≠

# methods

function Base.:(get)(gene::Gene)::Bool
    return copy(gene.expression)
end # get

function set!(gene::Gene, expression::Bool)
    gene.expression = copy(expression)
    return nothing
end # set!

function isDominant(gene::Gene)::Bool
    if gene == dominant
        return true
    else
        return false
    end
end # isDominant

function isRecessive(gene::Gene)::Bool
    if gene == recessive
        return true
    else
        return false
    end
end # isRecessive

function Base.:(copy)(gene::Gene)::Gene
    expression = get(gene)
    return Gene(expression)
end # copy

function toBinaryString(gene::Gene)::String
    if isRecessive(gene)
        s = "0"
    else
        s = "1"
    end
    return s
end # toBinaryString

"""
Function *mutate!* performs a random flipping of a gene's expression at a specified probability.
"""
function mutate!(gene::Gene, probability_mutation::Real)
    if probability_mutation < 0.0 || probability_mutation ≥ 1.0
        error("Probability for mutation must belong to unit interval [0, 1).")
    end
    if probability_mutation > rand()
        if isDominant(gene)
            set!(gene, recessive)
        else
            set!(gene, dominant)
        end
    end
    return nothing
end # mutate!

# Methods for storing and retrieving a Gene to and from a file.

function toFile(gene::Gene, json_stream::IOStream)
    if isopen(json_stream)
        (path, dotType) = splitext(string(typeof(gene)))
        type = ""
        for i in 2:length(dotType)
            type = string(type, dotType[i])
        end
        PF.toFile(type, json_stream)
        if isDominant(gene)
            PF.toFile("dominant", json_stream)
        else
            PF.toFile("recessive", json_stream)
        end
    else
        error("The supplied JSON stream is not open.")
    end
    return nothing
end # toFile

function fromFile(::Type{Gene}, json_stream::IOStream)::Gene
    if isopen(json_stream)
        type = PF.fromFile(String, json_stream)
        if !(isequal(type, "Gene"))
            error("Unknown type. Cannot be parsed from file.")
        end
        expression = PF.fromFile(String, json_stream)
        if isequal(expression, "dominant")
            gene = Gene(dominant)
        else
            gene = Gene(recessive)
        end
    else
        error("The supplied JSON stream is not open.")
    end
    return gene
end # fromFile
