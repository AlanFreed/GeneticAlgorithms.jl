"""
Parent type for all parameter types to be supplied to constructors of type MyModel.
```julia
abstract type Parameters end
```

# An example

Consider a model with two parameters named, say, *a* and *b*, i.e., consider
```julia
mutable struct MyParameters <: Parameters
    a::PF.PhysicalScalar
    b::PF.PhysicalScalar
end
```

## **IMPORTANT** 

It is assumed (required) that each field in an implementation of this abstract type be an instance of type PF.PhysicalScalar, viz., their fields will likely have physical units, e.g., an acceleration has units of m/s² in the SI system of units.

# Metaprogramming

Concrete implementations of the above abstract type, e.g., MyParameters, will have a variety of methods preattached to them. 

## For example

Upon creating an object, say
```julia
my_parameters = MyParameters(a::PF.PhysicalScalar, b::PF.PhysicalScalar)
```
object *my_parameters* will have a collection of prebuilt methods:

### Prebuilt methods

These include: *get_parameter*, *get_parameters*, *get_parameter_name*, *get_parameter_symbol*, `get_parameter_index*, *get_parameter_units*, *get_parameter_value* and *set_parameter_value!*.

# Additional required programming

Required methods to be supplied by the user include the following four methods.

## For example

For an implementation of type MyParameters, these four required methods look like:
```julia
function Base.:(copy)(my_parameters::MyParameters)::MyParameters
   ≪ code ≫
end # copy
```

```julia
function toString(my_parameters::MyParameters)::String
   ≪ code ≫
end # toString
```

```julia
function toFile(my_parameters::MyParameters, json_stream::IOStream)
   ≪ code ≫
end # toFile
```

```julia
function fromFile(::Type{MyParameters}, json_stream::IOStream)::MyParameters
   ≪ code ≫
end # fromFile
```
"""
abstract type Parameters end

# unexported methods

function _index_checks(my_parameters::Parameters, index::Int)::Bool
    if supertype(typeof(my_parameters)) ≠ Parameters
        error("The super type of my_parameters must be abstract type Parameters.")
    end
    N = fieldcount(typeof(my_parameters))
    if index < 1 || index > N
        print(string("The supplied parameter index ", index))
        println(string(" lies outside of its range [1, ", N, "]."))
        return false
    else
        return true
    end
end # _index_checks

function _symbol_checks(my_parameters::Parameters, symbol::Symbol)::Bool
    if supertype(typeof(my_parameters)) ≠ Parameters
        error("The super type of my_parameters must be abstract type Parameters.")
    end
    index = fieldindex(typeof(my_parameters), symbol, false)
    if index == 0
        println(string("Symbol ", symbol, " does not exist in my_parameters."))
        return false
    else
        return true
    end
end # _symbol_checks

# exported methods

"""
```julia
length(my_parameters::Parameters)::Int
```
Returns the number of model parameters held as fields in *Parameters* implementation.
"""
function Base.:(length)(my_parameters::Parameters)::Int
    if supertype(typeof(my_parameters)) ≠ Parameters
        error("The super type of my_parameters must be abstract type Parameters.")
    end
    N = fieldcount(typeof(my_parameters))
    return N
end # length

"""
```julia
get_parameter_symbol(my_parameters::Parameters, index::Int)::Symbol
```
Returns the symbol of a parameter as an instance of Symbol for that parameter located at entry *index* in data stucture *my_parameters*.
"""
function get_parameter_symbol(my_parameters::Parameters, index::Int)::Symbol
    if !(_index_checks(my_parameters, index))
        error("Invalid index in a call to get_parameter_symbol.")
    end
    symbol = fieldname(typeof(my_parameters), index)
    return symbol
end # get_parameter_symbol

"""
```julia
get_parameter_index(my_parameters::Parameters, symbol::Symbol)::Int
```
Returns the index of a parameter in *my_parameters* as an instance of Int for that parameter whose symbol is *symbol*.
"""
function get_parameter_index(my_parameters::Parameters, symbol::Symbol)::Int
    if !(_symbol_checks(my_parameters, symbol))
        error("Invalid symbol in a call to get_parameter_index.")
    end
    index = fieldindex(typeof(my_parameters), symbol)
    return index
end # get_parameter_index

"""
```julia
get_parameter_name(my_parameters::Parameters, symbol::Symbol)::String
get_parameter_name(my_parameters::Parameters, index::Int)::String
```
Returns the name of a parameter as a String belonging to that field in *my_parameters* located by either *symbol* or *index*.
"""
function get_parameter_name(my_parameters::Parameters, index::Int)::String
    symbol = get_parameter_symbol(my_parameters, index)
    name   = String(symbol)
    return name
end # get_parameter_name

function get_parameter_name(my_parameters::Parameters, symbol::Symbol)::String
    if !(_symbol_checks(my_parameters, symbol))
        error("Invalid symbol in a call to get_parameter_name.")
    end
    name = String(symbol)
    return name
end # get_parameter_name

"""
```julia
get_parameter_units(my_parameters::Parameters, symbol::Symbol)::PF.PhysicalUnits
get_parameter_units(my_parameters::Parameters, index::Int)::PF.PhysicalUnits
```
Returns the physical system of units, i.e., an instance of PF.PhysicalUnits, belonging to that field in *my_parameters* located by either *symbol* or *index*.
"""
function get_parameter_units(my_parameters::Parameters, symbol::Symbol)::PF.PhysicalUnits
    if !(_symbol_checks(my_parameters, symbol))
        error(string("Symbol ", symbol, " does not exist in my_parameters."))
    end
    scalar = getfield(my_parameters, symbol)
    if !(isa(scalar, PF.PhysicalScalar))
        error("All fields in my_parameters must be of type PhysicalScalar.")
    end
    units = scalar.units
    return PF.copy(units)
end # get_parameter_units

function get_parameter_units(my_parameters::Parameters, index::Int)::PF.PhysicalUnits
    if !(_index_checks(my_parameters, index))
        error(string("Index ", index, " does not exist in my_parameters."))
    end
    symbol = fieldname(typeof(my_parameters), index)
    scalar = getfield(my_parameters, symbol)
    if !(isa(scalar, PF.PhysicalScalar))
        error("All fields in my_parameters must be of type PhysicalScalar.")
    end
    units = scalar.units
    return PF.copy(units)
end # get_parameter_units

"""
```julia
get_parameter_value(my_parameters::Parameters, symbol::Symbol)::Real
get_parameter_value(my_parameters::Parameters, index::Int)::Real
```
Returns the numeric value of a parameter as a *Real* for that parameter in *my_parameters* located by either *symbol* or *index*.
"""
function get_parameter_value(my_parameters::Parameters, symbol::Symbol)::Real
    if !(_symbol_checks(my_parameters, symbol))
        error(string("Symbol ", symbol, " does not exist in my_parameters."))
    end
    scalar = getfield(my_parameters, symbol)
    if !(isa(scalar, PF.PhysicalScalar))
        error("All fields in my_parameters must be of type PhysicalScalar.")
    end
    value = scalar.value
    return PF.copy(value)
end # get_parameter_value

function get_parameter_value(my_parameters::Parameters, index::Int)::Real
    if !(_index_checks(my_parameters, index))
        error(string("Index ", index, " does not exist in my_parameters."))
    end
    symbol = fieldname(typeof(my_parameters), index)
    scalar = getfield(my_parameters, symbol)
    if !(isa(scalar, PF.PhysicalScalar))
        error("All fields in my_parameters must be of type PhysicalScalar.")
    end
    value = scalar.value
    return PF.copy(value)
end # get_parameter_value

"""
```julia
set_parameter_value!(my_parameters::Parameters, value::Real, symbol::Symbol)
set_parameter_value!(my_parameters::Parameters, value::Real, index::Int)
```
Assigns a *value* to that parameter in *my_parameters* located by either *symbol* or *index*. Only the value of a PhysicalScalar can be reset. Its PhysicalUnits cannot.
"""
function set_parameter_value!(my_parameters::Parameters, value::Real, symbol::Symbol)
    if !ismutable(typeof(my_parameters))
        msg = string("Type ", typeof(my_parameters), " must be a mutable ")
        msg = string(msg, "to be able to call set_parameters_value!.")
        error(msg)
    end
    if !(_symbol_checks(my_parameters, symbol))
        error(string("Symbol ", symbol, " does not exist in my_parameters."))
    end
    scalar = getfield(my_parameters, symbol)
    if !(isa(scalar, PF.PhysicalScalar))
        error("All fields in my_parameters must be of type PhysicalScalar.")
    end
    PF.set!(scalar, value)
    setfield!(my_parameters, symbol, scalar)
    return nothing
end # set_parameter_value!

function set_parameter_value!(my_parameters::Parameters, value::Real, index::Int)
    symbol = get_parameter_symbol(my_parameters, index)
    set_parameter_value!(my_paramerers, value, symbol)
    return nothing
end # set_parameter_value!

"""
```julia
get_parameter(my_parameters::Parameters, symbol::Symbol)::PF.PhysicalScalar
get_parameter(my_parameters::Parameters, index::Int)::PF.PhysicalScalar
```
returns that parameter (an instance of PF.PhysicalScalar) located by either *symbol* or *index*.
"""
function get_parameter(my_parameters::Parameters, symbol::Symbol)::PF.PhysicalScalar
    if !(_symbol_checks(my_parameters, symbol))
        error(string("Symbol ", symbol, " does not exist in my_parameters."))
    end
    scalar = getfield(my_parameters, symbol)
    if !(isa(scalar, PF.PhysicalScalar))
        error("All fields in my_parameters must be of type PhysicalScalar.")
    end
    return PF.copy(scalar)
end # get_parameter

function get_parameter(my_parameters::Parameters, index::Int)::PF.PhysicalScalar
    if !(_index_checks(my_parameters, index))
        error(string("Index ", index, " does not exist in my_parameters."))
    end
    symbol = fieldname(typeof(my_parameters), index)
    scalar = getfield(my_parameters, symbol)
    if !(isa(scalar, PF.PhysicalScalar))
        error("All fields in my_parameters must be of type PhysicalScalar.")
    end
    return PF.copy(scalar)
end # get_parameter

"""
```julia
get_parameters(my_parameters)::Vector{PF.PhysicalScalar}
```
Repackages the *parameters* in a data structure *my_parameters* into a vector of PhysicalScalars.
"""
function get_parameters(my_parameters::Parameters)::Vector{PF.PhysicalScalar}
    if supertype(typeof(my_parameters)) ≠ Parameters
        error("The super type of my_parameters must be abstract type Parameters.")
    end
    N = fieldcount(typeof(my_parameters))
    parameters = Vector{PF.PhysicalScalar}(undef, N)
    for n in 1:N
        symbol = fieldname(typeof(my_parameters), n)
        scalar = getfield(my_parameters, symbol)
        if !(isa(scalar, PF.PhysicalScalar))
            error("All fields in my_parameters must be of type PhysicalScalar.")
        end
        parameters[n] = PF.copy(scalar)
    end
    return parameters
end # get_parameters
