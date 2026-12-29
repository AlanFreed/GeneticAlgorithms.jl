"""
A genome is a genetic container for chromosomes. A genome represents all parameters in a model being parameterized in terms of their genetic counterparts.

To simplify this help, we use the alias
```julia
import
    PhysicalFields as PF
```

# Type Genome

```julia
struct Genome
    parameters_constrained::Vector{Tuple{UInt8,UInt8}}
    sex::Sex
    genes::UInt16
    chromosomes::UInt8
    genotypes::Vector{Chromosome}
end
```
where
1. *parameters_constrained* provides parameter constraints as tuple pairs, e.g., tuple (l, r) imposes a constraint of θ[l] < θ[r] where θ is a vector of parameters.
2. *sex* specifies the sex of that creature for which this genome is assigned.
3. *genes* specifies the number of genes that comprise a genome.
4. *chromosomes* specifies the number of chromosomes that comprise a genome.
5. *genotypes* provides the genetic material, viz., the chromosomes comprising a genome.

## Constructors

```julia
g = Genome(parameters_min::Vector{PF.PhysicalScalars},
           parameters_max::Vector{PF.PhysicalScalars},
           parameters_constrained::Vector{Tuple{UInt8,UInt8}},
           sex::Sex,
           significant_figures::UInt8)
```
where
1. *parameters_min* is a vector containing the minimum values for each phenotype (each parameter in the model) being parameterized, i.e., θₘᵢₙ[i].
2. *parameters_max* is a vector containing the maximum values for each phenotype in the model being parameterized, i.e., θₘₐₓ[i].
3. *parameters_constrained* is a vector containing constraints between parameters, if any exit. If not, the user should send `parameters_constrained = nothing` to this constructor.
4. *sex* specifies the sex of that creature which is associated with this genome.
5. *significant_figures* specifies the number of digits in accuracy sought by a solution for the model's parameters.

An alternative constructor is
```julia
g = Genome(parameters_min::Parameters,
           parameters_max::Parameters,
           parameters_constrained::Vector{Tuple{UInt8,UInt8}},
           sex::Sex,
           significant_figures::UInt8)
```
where the supertype of `parameters_min` and `parameters_max` is the abstract type `Parameters`.

### **NOTE**:

If `parameters_min[i] ≈ parameters_max[i]`, then the phenotype being represented by the chromosome at index i will be taken to be constant, fixed to the value of this collapsed range.

## Operators and methods

Those associated with type Genome include:
>   `==`, `≠`, `getindex`, `setindex!`, `get_parameter`, `get_parameter_units`, `get_parameter_value`, `set_parameter_value!`, `copy`, `crossover`, `toBinaryString`, `toString`, `toFile` and `fromFile`.
"""
struct Genome
    # Field that helps establish the parameters.
    parameters_constrained::Vector{Tuple{UInt8,UInt8}}
    # Fields that describe the genome.
    genes::UInt16
    chromosomes::UInt8
    genotypes::Vector{Chromosome}    # Elements of genotypes are mutable.

    # constructors

    function Genome(parameters_min::Vector{PF.PhysicalScalars},
                    parameters_max::Vector{PF.PhysicalScalars}, 
                    parameters_constrained::Vector{Tuple{UInt8,UInt8}}, 
                    significant_figures::UInt8)
        # verify input
        if length(parameters_min) ≠ length(parameters_max)
            msg = "Vectors parameters_min and parameters_max "
            msg = string(msg, "must have the same length.")
            throw(DimensionMismatch, msg)
        end
        chromosomes = UInt8(length(parameters_min))
        for chromosome in 1:chromosomes
            p_min = parameters_min[chromosome]
            p_max = parameters_max[chromosome]
            if p_min.units ≠ p_max.units
                msg = string("parameters_min[", PF.toString(chromosome), "] and ")
                msg = string(msg, "parameters_max[", PF.toString(chromosome), "]\n")
                msg = string(msg, "must have the same physical units.")
                error(msg)
            end
        end
        if parameters_constrained ≠ nothing
            constrained = length(parameters_constrained)
            for constraint in 1:constrained
                (p_left, p_right) = parameters_constrained[constraint]
                if p_left == p_right
                    error("A parameter constraint can only exist between two different parameters.")
                end
                if p_left < 1 || p_left > chromosomes || p_right < 1 || p_right > chromosomes
                    msg = "Constrained parameters must be bound to the interval [1, "
                    msg = string(msg, PF.toString(chromosomes), "].")
                    error(msg)
                end
            end
        end

        # Create a genome with randomly assigned genes in each chromosome.
        genotypes = Vector{Chromosome}(undef, chromosomes)
        for chromosome in 1:chromosomes
            genotypes[chromosome] = Chromosome(parameters_min[chromosome],
                                               parameters_max[chromosome], 
                                               significant_figures)
        end

        genes = UInt16(0)
        for chromosome in 1:chromosomes
            a_chromosome = genotypes[chromosome]
            genes = genes + UInt16(a_chromosome.genes)
        end

        new(parameters_constrained, genes, chromosomes, genotypes)
    end
    
    function Genome(parameters_min::Parameters,
                    parameters_max::Parameters, 
                    parameters_constrained::Vector{Tuple{UInt8,UInt8}}, 
                    significant_figures::UInt8)
        vector_parameters_min = get_parameters(parameters_min)
        vector_parameters_max = get_parameters(parameters_max)
        
        genome = Genome(vector_parameters_min, vector_parameters_max, 
                        parameters_constrained, significant_figures)
                        
        return genome
    end
                    
    function Genome(parameters_constrained::Vector{Tuple{UInt8,UInt8}},
                    genes::UInt16,
                    chromosomes::UInt8, 
                    genotypes::Vector{Chromosome})
        # verify input
        if parameters_constrained ≠ nothing
            constrained = length(parameters_constrained)
            for constraint in 1:constrained
                (p_left, p_right) = parameters_constrained[constraint]
                if p_left == p_right
                    error("A parameter constraint can only exist between two different parameters.")
                end
                if p_left < 1 || p_left > chromosomes || p_right < 1 || p_right > chromosomes
                    msg = "Constrained parameters must be bound to the interval [1, "
                    msg = string(msg, PF.toString(chromosomes), "].")
                    error(msg)
                end
            end
        end
        if chromosomes ≠ length(genotypes)
            error("The number of chromosomes does not equate with the length of genotypes.")
        end
        my_genes = 0
        for chromosome in 1:chromosomes
            my_chromosome = genome.genotypes[chromosome]
            my_genes      = my_genes + my_chromosome.genes
        end
        if my_genes ≠ genes
            error("The number of genes does not equate with the genes of the genotypes.")
        end
        
        new(parameters_constrained, genes, chromosomes, genotypes)
    end
end # Genome

# operators

function Base.:(==)(genome_left::Genome, genome_right::Genome)::Bool
    if (genome_left.parameters_constrained ≠ nothing && 
        genome_right.parameters_constrained ≠ nothing)
        if (length(genome_left.parameters_constrained) ≠ 
            length(genome_right.parameters_constrained)
            return false
        end
        constrained = length(genome_left.parameters_constrained)
        for constraint in 1:constrained
        if (genome_left.parameters_constrained[constraint] ≠
            genome_right.parameters_constrained[constraint])
            return false
        end
    end
    if genome_left.genes ≠ genome_right.genes
        return false
    end
    if genome_left.chromosomes ≠ genome_right.chromosomes
        return false
    end
    for chromosome in 1:genome_left.chromosomes
        if genome_left.genotypes[chromosome] ≠ genome_right.genotypes[chromosome]
            return false
        end
    end
    return true
end # ==

function Base.:≠(genome_left::Genome, genome_right::Genome)::Bool
    return !(genome_left == genome_right)
end # ≠

# methods

function Base.:(getindex)(genome::Genome, index::Int)::Chromosome
    if index < 1 || index > genome.chromosomes
        msg = "Admissible chromosome indices are ∈ [1…"
        msg = string(msg, PF.toString(genome.chromosomes), "].")
        throw(DimensionMismatch(msg))
    end
    chromosome = genome.genotypes[index]
    return copy(chromosome)
end # getindex

function Base.:(setindex!)(genome::Genome, chromosome::Chromosome, index::Int)
    if index < 1 || index > genome.chromosomes
        msg = "Admissible chromosome indices are ∈ [1…"
        msg = string(msg, PF.toString(genome.chromosomes), "].")
        throw(DimensionMismatch(msg))
    end
    a_chromosome = copy(genome.genotypes[index])
    if (a_chromosome.parameter_min ≈ chromosome.parameter_min &&
        a_chromosome.parameter_max ≈ chromosome.parameter_max &&
        a_chromosome.genes == chromosome.genes &&
        a_chromosome.expressions == chromosome.expressions)
        for gene in 1:chromosome.genes
            a_chromosome.genotype[gene] = chromosome.genotype[gene]
        end
        genome.genotype[index] = a_chromosome
    else
        error("To assign a new chromosome (vector of genes) the data fields must be equivalent.")
    end
    return nothing
end # setindex!

function Base.:(copy)(genome::Genome)::Genome
    if genome.parameters_constrained == nothing
        parameters_constrained = nothing
    else
        constraints = length(genome.parameters_constrained)
        parameters_constrained = Vector{Tuple{UInt8,UInt8}}(undef, constraints)
        for constraint in 1:constraints
            (p_left, p_right) = genome.parameters_constrained[constraint]
            parameters_constrained[constraint] = (copy(p_left), copy(p_right))
        end
    end
    genes = UInt16(copy(genome.genes))
    chromosomes = UInt8(copy(genome.chromosomes))
    genotypes = Vector{Chromosome}(undef, chromosomes)
    for chromosome in 1:chromosomes
        genotypes[chromosome] = copy(genome.genotypes[chromosome])
    end
    return Genome(parameters_constrained, genes, chromosomes, genotypes)
end # copy

function toBinaryString(genome::Genome)::String
    s = ""
    for i in 1:genome.chromosomes
        chromosome = genome.genotypes[i]
        if genome.chromosomes < 10
            s = string(s, i, ": ", toBinaryString(chromosome))
        elseif genome.chromosomes < 100
            if i < 10
                s = string(s, i, ":  ", toBinaryString(chromosome))
            else
                s = string(s, i, ": ", toBinaryString(chromosome))
            end
        else
            if i < 10
                s = string(s, i, ":   ", toBinaryString(chromosome))
            elseif i < 100
                s = string(s, i, ":  ", toBinaryString(chromosome))
            else
                s = string(s, i, ": ", toBinaryString(chromosome))
            end
        end
        if i < genome.chromosomes
            s = string(s, "\n")
        end
    end
    return s
end # toBinaryString

function toString(genome::Genome)::String
    s = ""
    for i in 1:genome.chromosomes
        chromosome = genome.genotypes[i]
        phenotype  = decode(chromosome)
        if genome.chromosomes < 10
            if phenotype.value > -0.0
                s = string(s, i, ":  ", PF.toString(phenotype))
            else
                s = string(s, i, ": ", PF.toString(phenotype))
            end
        elseif genome.chromosomes < 100
            if phenotype.value > -0.0
                if i < 10
                    s = string(s, i, ":    ", PF.toString(phenotype))
                elseif i < 100
                    s = string(s, i, ":   ", PF.toString(phenotype))
                else
                    s = string(s, i, ":  ", PF.toString(phenotype))
                end
            else
                if i < 10
                    s = string(s, i, ":   ", PF.toString(phenotype))
                elseif i < 100
                    s = string(s, i, ":  ", PF.toString(phenotype))
                else
                    s = string(s, i, ": ", PF.toString(phenotype))
                end
            end
        end
        if i < genome.chromosomes
            s = string(s, "\n")
        end
    end
    return s
end # toString

function crossover(parent_♂::Genome, parent_♀::Genome, child_sex::Sex,
                   probability_mutation::Real, probability_crossover::Real)::Genome
    # verify input
    if (parent_♂.parameters_constrained ≠ nothing &&
        parent_♀.parameters_constrained ≠ nothing)
        if length(parent_♂.parameters_constrained) ≠ length(parent_♀.parameters_constrained)
            error("The number of parameter constraints differs between the two parents.")
        end
        constrained = length(parent_♂.parameters_constrained)
        for constraint in 1:constrained
            if (parent_♂.parameters_constrained[constraint] ≠ 
                parent_♀.parameters_constrained[constraint])
                error("Parameter constraints for the two parents were not equal.")
            end
        end
        parameters_constrained = Vector{Tuple{UInt8,UInt8}}(undef, constrained)
        for constraint in 1:constrained
            parameters_constrained[constraint] = parent_♂.parameters_constrained[constraint]
        end
    else
        parameters_constrained = nothing
    end
    genes       = parent_♂.genes
    chromosomes = parent_♂.chromosomes
    genotypes   = Vector{Chromosome}(undef, chromosomes)
    for chromosome in 1:chromosomes
        genotypes[chromosome] = crossover(parent_♂.genotypes[chromosome],
                                          parent_♀.genotypes[chromosome],
                                          child_sex,
                                          probability_mutation,
                                          probability_crossover)
    end
    child = Genome(parameters_constrained, genes, chromosomes, genotypes)
    return child
end # crossover

# Extracting and assigning a model's parameters from/to a creature's genome.

function get_parameter(genome::Genome, index::Int)::PF.PhysicalScalar
    if index < 1 || index > genome.chromosomes
        msg = "Admissible chromosome indices are ∈ [1…"
        msg = string(msg, PF.toString(genome.chromosomes), "].")
        throw(DimensionMismatch(msg))
    end
    chromosome = genome.genotypes[index]
    return get_parameter(chromosome)
end # get_parameter

function get_parameter_units(genome::Genome, index::Int)::PF.PhysicalUnits
    if index < 1 || index > genome.chromosomes
        msg = "Admissible chromosome indices are ∈ [1…"
        msg = string(msg, PF.toString(genome.chromosomes), "].")
        throw(DimensionMismatch(msg))
    end
    chromosome = genome.genotypes[index]
    return get_parameter_units(chromosome)
end # get_parameter_units

function get_parameter_value(genome::Genome, index::Int)::Real
    if index < 1 || index > genome.chromosomes
        msg = "Admissible chromosome indices are ∈ [1…"
        msg = string(msg, PF.toString(genome.chromosomes), "].")
        throw(DimensionMismatch(msg))
    end
    chromosome = genome.genotypes[index]
    return get_parameter_value(chromosome)
end # get_parameter_value

function set_parameter_value!(genome::Genome, value::Real, index::Int)
    if index < 1 || index > genome.chromosomes
        msg = "Admissible chromosome indices are ∈ [1…"
        msg = string(msg, PF.toString(genome.chromosomes), "].")
        throw(DimensionMismatch(msg))
    end
    chromosome = genome.genotypes[index]
    set_parameter_value!(chromosome, value)
    return nothing
end # set_parameter_value!

# Methods for storing and retrieving a Genome to and from a file.

function toFile(genome::Genome, json_stream::IOStream)
    if isopen(json_stream)
        (path, dotType) = splitext(string(typeof(genome)))
        type = ""
        for i in 2:length(dotType)
            type = string(type, dotType[i])
        end
        PF.toFile(type, json_stream)
        len = length(genome.parameters_constrained)
        PF.toFile(len, json_stream)
        for i in 1:len
            (int1, int2) = genome.parameters_constrained[i]
            PF.toFile(int1, json_stream)
            PF.toFile(int2, json_stream)
        end
        PF.toFile(genome.genes, json_stream)
        PF.toFile(genome.chromosomes, json_stream)
        len = length(genome.genotypes)
        PF.toFile(len, json_stream)
        for i in 1:len
            toFile(genome.genotypes[i], json_stream)
        end
    else
        error("The supplied JSON stream is not open.")
    end
    return nothing
end

function fromFile(::Type{Genome}, json_stream::IOStream)::Genome
    if isopen(json_stream)
        type = PF.fromFile(String, json_stream)
        if !(isequal(type, "Genome")
            error("Unknown type. Cannot be parsed from file.")
        end
        len = PF.fromFile(Int, json_stream)
        parameters_constrained = Vector{Tuple{UInt8,UInt8}}(undef, len)
        for i in 1:len
            int1 = PF.fromFile(UInt8, json_stream)
            int2 = PF.fromFile(UInt8, json_stream)
            parameters_constrained[i] = (int1, int2)
        end
        genes = PF.fromFile(UInt16, json_stream)
        chromosomes = PF.fromFile(UInt8, json_stream)
        len = PF.fromFile(Int, json_stream)
        genotypes = Vector{Chromosome}(undef, len)
        for i in 1:len
            genotypes[i] = fromFile(Chromosome, json_stream)
        end
    else
        error("The supplied JSON stream is not open.")
    end
    return Genome(parameters_constrained, genes, chromosomes, genotypes)
end
