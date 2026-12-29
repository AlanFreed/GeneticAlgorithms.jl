"""
A chromosome is a genetic container of genes. In this implementation of a genetic algorithm, each chromosome represents a parameter (an unknown scalar field in some model to be parameterized). Genetic processes (mutation and crossover) adjust these chromosomes through evolutionary processes, and therefore, their associated parametric values change over the generations. A chromosome is a gray binary representation of a model's real-valued parameter, say θ.

Chromosomes are where genetics and optimization meet.

To simplify this help, we use the alias
```julia
import
    PhysicalFields as PF
```

# Type Chromosome

```julia
struct Chromosome
    parameter_min::PF.PhysicalScalar
    parameter_max::PF.PhysicalScalar
    genes::UInt8
    expressions::UInt128
    genotype::Vector{Gene}
end
```
where
1. *parameter_min* specifies the minimum scalar value that it can represent, i.e., θₘᵢₙ (otherwise known as a phenotype, its numeric value).
2. *parameter_max* specifies the maximum scalar value that it can represent, i.e., θₘₐₓ (otherwise known as a phenotype, its numeric value).
3. *genes* specifies the number of genes that comprise a chromosome.
4. *expressions* specifies the number of gene expressions that this chromosome can represent.
5. *genotype* provides the genetic material, viz., the genes comprising this chromosome (phenotype is the iologic antithesis to its genotype).

## Constructors

The constructor most likely to be called by the user is
```julia
chromosome = Chromosome(parameter_min::PF.PhysicalScalar,
                        parameter_max::PF.PhysicalScalar,
                        significant_figures::UInt8)
```
where `parameter_min` and `parameter_max` are described above, while `significant_figures` specifies the number of digits in accuracy sought by a solution for the model's parameters.

The general constructor called, e.g., by JSON is
```julia
chromosome = Chromosome(parameter_min::PF.PhysicalScalar,
                        parameter_max::PF.PhysicalScalar,
                        genes::UInt8, 
                        expressions::UInt128, 
                        genotype::Vector{Gene})
```

### **NOTE**: 

If `parameter_min ≈ parameter_max`, then the phenotype being represented by this chromosome will be taken to be constant, i.e., fixed to the value of this collapsed range, with fields `genes` and `expressions` being set to 0 and 1, respectively.

## Operators and methods 

Those associated with objects of type Chromosome include:
>   `==`, `≠`, `getindex`, `setindex!`, `get_parameter`, `get_parameter_units`, `get_parameter_value`, `set_parameter_value!`, `copy`, `mutate!`, `crossover`, `decode`, `encode!`, `toBinaryString`, `toString`, `toFile` and `fromFile`.
"""
struct Chromosome
    # Fields used to describe a parameter.
    parameter_min::PF.PhysicalScalar
    parameter_max::PF.PhysicalScalar
    # Fields used to describe a chromosome as genetic material.
    genes::UInt8
    expressions::UInt128
    genotype::Vector{Gene}    # Elements of genotype are mutable via setindex!.

    # constructor

    function Chromosome(parameter_min::PF.PhysicalScalar, 
                        parameter_max::PF.PhysicalScalar,
                        significant_figures::UInt8)
        # Verify the input.
        if parameter_min.units ≠ parameter_max.units
            error("A parameter's bounds must have the same physical units.")
        end
        if parameter_min ≈ parameter_max
            # Handle the case of a fixed parameter.
            parameter_min = parameter_max
            genes         = UInt8(0)
            expressions   = UInt128(1)
            genotype      = Vector{Gene}(undef, 0)
        else
            # Verify the input.
            if parameter_min > parameter_max
                error("Cannot create a chromosome unless parameter_max ≥ parameter_min.")
            end

            # Number of decades that span [parameter_min, parameter_max].
            if parameter_min.value > 0.0
                log_decades = log10(parameter_max.value/parameter_min.value)
            elseif parameter_max.value < 0.0
                log_decades = log10(parameter_min.value/parameter_max.value)
            elseif parameter_min.value ≈ 0.0
                log_decades = log10(parameter_max.value)
            elseif parameter_max.value ≈ 0.0
                log_decades = log10(-parameter_min.value)
            else # parameter_min < 0.0 and parameter_max > 0.0
                log_decades = log10(-parameter_min.value*parameter_max.value)
            end
            if log_decades > 0.0
                decades = UInt8(ceil(log_decades))
            else
                decades = UInt8(abs(floor(log_decades)))
            end
            if decades < 1
                decades = UInt8(1)
            end
            if decades > 9
                decades = UInt8(9)
            end

            # Number of genes per decade of span in the parameter range.
            if significant_figures < 2
                genes_per_decade = UInt8(7)
            elseif significant_figures == 2
                genes_per_decade = UInt8(10)
            elseif significant_figures == 3
                genes_per_decade = UInt8(14)
            elseif significant_figures == 4
                genes_per_decade = UInt8(17)
            elseif significant_figures == 5
                genes_per_decade = UInt8(20)
            elseif significant_figures == 6
                genes_per_decade = UInt8(24)
            else
                genes_per_decade = UInt8(27)
            end

            # Number of genes and the number of possible gene expressions.
            genes = genes_per_decade * decades
            # 243 = decades (=9) * genes_per_decade (=27)
            if genes > 243
                genes = UInt8(243)
            end
            expressions = UInt128(2)^genes - 1

            # This constructor creates a random genotype
            genotype = Vector{Gene}(undef, genes)
            
            # Use the following temporary variables.
            binary    = Vector{Bool}(undef, genes)
            gray      = Vector{Bool}(undef, genes)
            atinteger = rand(1:expressions)
            gene      = genes
            
            # The lower-order binary bits are randomly assigned: dominant or recessive.
            while atinteger > 0 && gene > 0
                if atinteger % 2 == 0
                    binary[gene] = recessive
                else
                    binary[gene] = dominant
                end
                atinteger = atinteger ÷ 2
                gene      = gene - 1
            end
            
            # The remaining higher-order binary bits are zeros, i.e., recessive.
            for i in gene:-1:1
                binary[i] = recessive
            end
            
            # Convert to a gray binary.
            gray[1] = binary[1]
            for i in 2:genes
                gray[i] = binary[i-1] ⊻ binary[i]
            end
            
            # Assign a gray encoding of this binary set to the genotype.
            for i in 1:genes
                if gray[i] == dominant
                    genotype[i] = Gene(dominant)
                else
                    genotype[i] = Gene(recessive)
                end
            end
        end

        new(parameter_min, parameter_max, genes, expressions, genotype)
    end

    function Chromosome(parameter_min::PF.PhysicalScalar, 
                        parameter_max::PF.PhysicalScalar,
                        genes::UInt8, 
                        expressions::UInt128, 
                        genotype::Vector{Gene})
        # Verify the input.
        if parameter_min.units ≠ parameter_max.units
            error("A parameter's bounds must have the same physical units.")
        end
        if parameter_min ≈ parameter_max
            # Handle the case of a fixed parameter.
            parameter_min = parameter_max
            genes         = UInt8(0)
            expressions   = UInt128(1)
            genotype      = Vector{Gene}(undef, 0)
        else
            if parameter_min > parameter_max
                error("Cannot create a chromosome unless parameter_max ≥ parameter_min.")
            end
            if length(genotype) ≠ genes
                error("The length of the genotype does not equal the number of genes.")
            end
        end
        
        new(parameter_min, parameter_max, genes, expressions, genotype)
    end
end # Chromosome

# operators

function Base.:(==)(chromosome_left::Chromosome, chromosome_right::Chromosome)::Bool
    if (chromosome_left.parameter_min.units ≠ chromosome_right.parameter_min.units ||
        chromosome_left.parameter_max.units ≠ chromosome_right.parameter_max.units ||
        chromosome_left.parameter_min.units ≠ chromosome_right.parameter_max.units)
        return false
    end
    if chromosome_left.genes ≠ chromosome_right.genes
        return false
    end
    if chromosome_left.expressions ≠ chromosome_right.expressions
        return false
    end
    genes = chromosome_left.genes
    for gene in 1:genes
        if chromosome_left.genotype[gene] ≠ chromosome_right.genotype[gene]
            return false
        end
    end
    return true
end # ==

function Base.:≠(chromosome_left::Chromosome, chromosome_right::Chromosome)::Bool
    return !(chromosome_left == chromosome_right)
end # ≠

# methods

function Base.:(getindex)(chromosome::Chromosome, index::Int)::Gene
    if chromosome.genes == 0
        return nothing
    else
        if index < 1 || index > chromosome.genes
            msg = "The index in getindex lies outside of its range [1, "
            msg = string(msg, PF.toString(chromosome.genes), "].")
            throw(DimensionMismatch(msg))
        end
        gene = chromosome.genotype[index]
        return copy(gene)
    end
end # getindex

function Base.:(setindex!)(chromosome::Chromosome, gene::Gene, index::Int)
    if chromosome.genes == 0
        return nothing
    end
    if index < 1 || index > chromosome.genes
        msg = "Admissible gene indices for setindex! are ∈ [1…"
        msg = string(msg, PF.toString(chromosome.genes), "].")
        throw(DimensionMismatch(msg))
    end
    chromosome.genotype[index] = copy(gene)
    return nothing
end # setindex!

function Base.:(copy)(chromosome::Chromosome)::Chromosome
    parameter_min   = PF.copy(chromosome.parameter_min)
    parameter_max   = PF.copy(chromosome.parameter_max)
    genes           = UInt8(PF.copy(chromosome.genes))
    expressions     = UInt128(PF.copy(chromosome.expressions))
    genotype        = Vector{Gene}(undef, genes)
    for gene in 1:genes
        a_gene         = chromosome.genotype[gene]
        genotype[gene] = copy(a_gene)
    end
    return Chromosome(parameter_min, parameter_max, genes, expressions, genotype)
end # copy

function toBinaryString(chromosome::Chromosome)::String
    s = ""
    for gene in 1:chromosome.genes
        a_gene = chromosome.genotype[gene]
        s = string(s, toBinaryString(a_gene))
    end
    return s
end # toBinaryString

function toString(chromosome::Chromosome)::String
    return PF.toString(decode(chromosome))
end # toString

function mutate!(chromosome::Chromosome, probability_mutation::Real)
    for gene in 1:chromosome.genes
        a_gene = chromosome.genotype[gene]
        mutate!(a_gene, probability_mutation)
        chromosome.genotype[gene] = a_gene
    end
    return nothing
end # mutate!

function crossover(parent_♂::Chromosome, parent_♀::Chromosome, child_sex::Sex,
                   probability_mutation::Real, probability_crossover::Real)::Chromosome
    # verify input
    if probability_crossover < 0.0 || probability_crossover ≥ 1.0
        error("Probability of crossover must belong to unit interval [0, 1).")
    end

    # The crossover process.
    if parent_♂.genes == parent_♀.genes
        if isMale(child_sex)
            # The child is a male.
            parameter_min = PF.copy(parent_♂.parameter_min)
            parameter_max = PF.copy(parent_♂.parameter_max)
            genes         = UInt8(PF.copy(parent_♂.genes))
            expressions   = UInt128(PF.copy(parent_♂.expressions))
            genotype      = Vector{Gene}(undef, genes)
            for gene in 1:genes
                genotype[gene] = copy(parent_♂.genotype[gene])
            end
            child = Chromosome(parameter_min, parameter_max, genes, expressions, genotype)
            # Determine if and where gene splitting is to occur,
            # with the lower-order  binary bits being male, and
            # with the higher-order binary bits being female.
            if probability_crossover > rand()
                if child.genes > 3
                    xover = rand(2:child.genes-1)
                    for gene in xover:child.genes
                        child.genotype[gene] = copy(parent_♀.genotype[gene])
                    end
                elseif child.genes == 3
                    if rand() < 0.5
                        child.genotype[2] = copy(parent_♀.genotype[2])
                    end
                    child.genotype[3] = copy(parent_♀.genotype[3])
                elseif child.genes == 2
                    child.genotype[2] = copy(parent_♀.genotype[2])
                else
                    nothing
                end
            else
                # The child is a clone of its father.
            end
        else
            # The child is female.
            parameter_min = PF.copy(parent_♀.parameter_min)
            parameter_max = PF.copy(parent_♀.parameter_max)
            genes         = UInt8(PF.copy(parent_♀.genes))
            expressions   = UInt128(PF.copy(parent_♀.expressions))
            genotype      = Vector{Gene}(undef, genes)
            for gene in 1:genes
                genotype[gene] = copy(parent_♀.genotype[gene])
            end
            child = Chromosome(parameter_min, parameter_max, genes, expressions, genotype)
            # Determine if and where gene splitting is to occur,
            # with the lower-order  binary bits being female, and
            # with the higher-order binary bits being male.
            if probability_crossover > rand()
                if child.genes > 3
                    xover = rand(2:child.genes-1)
                    for gene in xover:child.genes
                        child.genotype[gene] = copy(parent_♂.genotype[gene])
                    end
                elseif child.genes == 3
                    if rand() < 0.5
                        child.genotype[2] = copy(parent_♂.genotype[2])
                    end
                    child.genotype[3] = copy(parent_♂.genotype[3])
                elseif child.genes == 2
                    child.genotype[2] = copy(parent_♂.genotype[2])
                else
                    nothing
                end
            else
                # The child is a clone of its mother.
            end
        end
    else
        msg = "Parents of a child must have the same number of genes."
        throw(DimensionMismatch(msg))
    end

    # Determine if a gene or two mutated during this crossover event.
    mutate!(child, probability_mutation)

    return child
end # crossover

#=
This algorithm is for mapping between binary and gray-binary codes. It considers
the most significant bit (MSB) is at the [Low] position of the code, while the 
least significant bit (LSB) associates with the [High] position of the code, 
in other words, e.g.,
    code = [1|0|1|1|0|0|1|0]
has a MSB of 1 and a LSB of 0.
=#

# Methods to decode a parameter.

function _gray2binary(gray::Vector{Bool})::Vector{Bool}
    bits   = length(gray)
    binary = Vector{Bool}(undef, bits)
    binary[1] = gray[1]
    for i in 2:bits
        binary[i] = binary[i-1] ⊻ gray[i]
    end
    return binary
end # _gray2binary

function _binary2integer(binary::Vector{Bool})::UInt128
    bits    = length(binary)
    integer = UInt128(0)
    power   = UInt128(1)
    for i in bits:-1:1
        if binary[i] == dominant
            integer = UInt128(integer + power)
        end
        power = UInt128(2power)
    end
    return integer
end # _binary2integer

function _integer2phenotype(chromosome::Chromosome,
                            integer::UInt128)::PF.PhysicalScalar
    value = Float64(BigFloat(PF.get(chromosome.parameter_min)) + 
                    (BigFloat(integer) / BigFloat(chromosome.expressions)) *
                    (BigFloat(PF.get(chromosome.parameter_max)) -
                     BigFloat(PF.get(chromosome.parameter_min))))
    units = chromosome.parameter_min.units
    phenotype = PF.PhysicalScalar(value, units)
    if phenotype < chromosome.parameter_min
        phenotype = chromosome.parameter_min
    end
    if phenotype > chromosome.parameter_max
        phenotype = chromosome.parameter_max
    end
    return phenotype
end # _integer2phenotype

"""
Function *decode* converts a chromosome's DNA into the physical scalar it represents.
"""
function decode(chromosome::Chromosome)::PF.PhysicalScalar
    if chromosome.genes == 0
        phenotype = copy(chromosome.parameter_max)
    else
        gray = Vector{Bool}(undef, chromosome.genes)
        for gene in 1:chromosome.genes
            if isDominant(chromosome.genotype[gene])
                gray[gene] = dominant
            else
                gray[gene] = recessive
            end
        end
        binary    = _gray2binary(gray)
        integer   = _binary2integer(binary)
        phenotype = _integer2phenotype(chromosome, integer)
    end
    return phenotype
end # decode

# Methods to encode a parameter.

function _phenotype2integer(chromosome::Chromosome,
                            phenotype::PF.PhysicalScalar)::UInt128
    fraction = ((BigFloat(PF.get(phenotype)) -
                 BigFloat(PF.get(chromosome.parameter_min)))
                / (BigFloat(PF.get(chromosome.parameter_max)) -
                   BigFloat(PF.get(chromosome.parameter_min)))) 
    integer  = UInt128(round(fraction * BigFloat(chromosome.expressions)))
    if integer < 0
        integer = UInt128(0)
    end
    return integer
end # _phenotype2integer

function _integer2binary(chromosome::Chromosome, integer::UInt128)::Vector{Bool}
    binary    = Vector{Bool}(undef, chromosome.genes)
    atinteger = integer
    gene      = chromosome.genes
    while atinteger > 0
        if atinteger % 2 == 0
            binary[gene] = recessive
        else
            binary[gene] = dominant
        end
        atinteger = atinteger ÷ 2
        gene      = gene - 1
    end
    # The remaining higher-order binary bits are zeros, i.e., recessive genes.
    for i in gene:-1:1
        binary[i] = recessive
    end
    return binary
end # _integer2binary

function _binary2gray(binary::Vector{Bool})::Vector{Bool}
    bits = length(binary)
    gray = Vector{Bool}(undef, bits)
    gray[1] = binary[1]
    for i in 2:bits
        gray[i] = binary[i-1] ⊻ binary[i]
    end
    return gray
end # _binary2gray

"""
Function *encode!* converts a physical scalar into the DNA of its chromosome.
"""
function encode!(chromosome::Chromosome, phenotype::PF.PhysicalScalar)
    # verify input
    if chromosome.parameter_max.units ≠ phenotype.units
        error("Phenotype's units are not equal to the chromosome's units.")
    end

    # handle the constant parameter
    if chromosome.genes == 0
        return nothing
    end
    
    # encode
    if (phenotype ≥ chromosome.parameter_min && phenotype ≤ chromosome.parameter_max)
        integer = _phenotype2integer(chromosome, phenotype)
        binary  = _integer2binary(chromosome, integer)
        gray    = _binary2gray(binary)
        for gene in 1:chromosome.genes
            if isDominant(Gene(gray[gene]))
                chromosome.genotype[gene] = Gene(dominant)
            else
                chromosome.genotype[gene] = Gene(recessive)
            end
        end
    else
        msg = "The phenotype to be assigned must lie within ["
        msg = string(msg, PF.toString(chromosome.parameter_min.value), ", ")
        msg = string(msg, PF.toString(chromosome.parameter_max.value), "] ")
        msg = string(msg, PF.toString(phenotype.units), ".")
        error(msg)
    end
    return nothing
end # encode

# Extracting and assigning a model's parameter from/to a creature's chromosome.

function get_parameter(chromosome::Chromosome)::PF.PhysicalScalar
    return decode(chromosome)
end # get_parameter

function get_parameter_units(chromosome::Chromosome)::PF.PhysicalUnits
    units = chromosome.parameter_min.units
    return copy(units)
end # get_parameter_units

function get_parameter_value(chromosome::Chromosome)::Real
    phenotype = decode(chromosome)
    return phenotype.value
end # get_parameter_value

function set_parameter_value!(chromosome::Chromosome, value::Real)
    units = chromosome.parameter_min.units
    parameter = PF.PhysicalScalar(value, units)
    encode!(chromosome, parameter)
end # set_parameter_value!

# Methods for storing and retrieving a Chromosome to and from a file.

function toFile(chromosome::Chromosome, json_stream::IOStream)
    if isopen(json_stream)
        (path, dotType) = splitext(string(typeof(chromosome)))
        type = ""
        for i in 2:length(dotType)
            type = string(type, dotType[i])
        end
        PF.toFile(type, json_stream)
        PF.toFile(chromosome.parameter_min, json_stream)
        PF.toFile(chromosome.parameter_max, json_stream)
        PF.toFile(chromosome.genes, json_stream)
        PF.toFile(chromosome.expressions, json_stream)
        for gene in 1:chromosome.genes
            toFile(chromosome.genotype[gene], json_stream)
        end
    else
        error("The supplied JSON stream is not open.")
    end
    return nothing
end # toFile

function fromFile(::Type{Chromosome}, json_stream::IOStream)::Chromosome
    if isopen(json_stream)
        type = PF.fromFile(String, json_stream)
        if !(isequal(type, "Chromosome"))
            error("Unknown type. Cannot be parsed from file.")
        end
        parameter_min = PF.fromFile(PF.PhysicalScalar, json_stream)
        parameter_max = PF.fromFile(PF.PhysicalScalar, json_stream)
        genes         = PF.fromFile(UInt8, json_stream)
        expressions   = PF.fromFile(UInt128, json_stream)
        genotype      = Vector{Gene}(undef, genes)
        for gene in 1:genes
            genotype[gene] = PF.fromFile(Gene, json_stream)
        end
    else
        error("The supplied JSON stream is not open.")
    end
    return Chromosome(parameter_min, parameter_max, genes, expressions, genotype)
end # fromFile
