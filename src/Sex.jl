"""
# Constant male

The constant used to denote the sex of a male creature.
```julia
const male
```

## For example

```julia
sex_of_male_creature = Sex(male)
```
"""
const male = true

"""
# constant female

The constant used to denote the sex of a female creature.
```julia
const female
```

## For example

```julia
sex_of_female_creature = Sex(female)
```
"""
const female = false


"""
# Type Sex

That type which specifies the sex of a creature.
```julia
struct Sex
    sex::Bool
end
```

## Operators and methods

Those aassociated with objects of type Sex include: 
>   `==`, `≠`, `isMale`, `isFemale`, `copy`, `toString`, `toFile` and `fromFile`.
"""
struct Sex
    sex::Bool
    
    # constructors
    function Sex(sex::Bool)
        new(sex)
    end
    
    function Sex()
        value = rand()  # Returns a random real from the interval [0, 1).
        if value < 0.5
            sex = male
        else
            sex = female
        end
        new(sex)
    end
end # Sex

# Methods pertaining to type Sex.

function Base.:(==)(sex_left::Sex, sex_right::Sex)::Bool
    if sex_left.sex == sex_right.sex
        return true
    else
        return false
    end
end # ==

function Base.:(==)(sex_left::Bool, sex_right::Sex)::Bool
    if sex_left == sex_right.sex
        return true
    else
        return false
    end
end # ==

function Base.:(==)(sex_left::Sex, sex_right::Bool)::Bool
    if sex_left.sex == sex_right
        return true
    else
        return false
    end
end # ==

function Base.:≠(sex_left::Sex, sex_right::Sex)::Bool
    return !(sex_left.sex == sex_right.sex)
end # ≠

function Base.:≠(sex_left::Bool, sex_right::Sex)::Bool
    return !(sex_left == sex_right.sex)
end # ≠

function Base.:≠(sex_left::Sex, sex_right::Bool)::Bool
    return !(sex_left.sex == sex_right)
end # ≠

function Base.:(copy)(sex::Sex)::Sex
    if isMale(sex)
        return Sex(male)
    else
        return Sex(female)
    end
end # copy

function toString(sex::Sex)::String
    if isMale(sex)
        s = "male"
    else
        s = "female"
    end
    return s
end # toString

function toFile(sex::Sex, json_stream::IOStream)
    if isopen(json_stream)
        (path, dotType) = splitext(string(typeof(sex)))
        type = ""
        for i in 2:length(dotType)
            type = string(type, dotType[i])
        end
        PF.toFile(type, json_stream)
        if isMale(sex)
            PF.toFile("male", json_stream)
        else
            PF.toFile("female", json_stream)
        end
    else
        error("The supplied JSON stream is not open.")
    end
    return nothing
end # toFile

function fromFile(::Type{Sex}, json_stream::IOStream)::Sex
    if isopen(json_stream)
        type = PF.fromFile(String, json_stream)
        if !isequal(type, "Sex")
            error("Unknown type. Cannot be parsed from file.")
        end
        sexOf = PF.fromFile(String, json_stream)
        if isequal(sexOf, "male")
            sex = Sex(male)
        else
            sex = Sex(female)
        end
    else
        error("The supplied JSON stream is not open.")
    end
    return sex
end # fromFile

function isMale(sex::Sex)::Bool
    if sex == male
        return true
    else
        return false
    end
end # isMale

function isFemale(sex::Sex)::Bool
    if sex == female
        return true
    else
        return false
    end
end # isFemale
