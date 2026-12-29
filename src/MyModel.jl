"""
Here resides an interface for users to establish their own models for parameterization.

To simplify this help, we use the aliases
```julia
import
    PhysicalFields    as PF,
    GeneticAlgorithms as GA
```

# Model

```julia
struct MyModel{::Type{MyParameters} < Parameters}
    my_parameters::MyParameters
    my_data::GA.MyData
end
```
where
1. *my_parameters* is a data structure of type MyParameters, which must be a subtype of the abstract type Parameters. Each field in MyParameters is to be a physical scalar of type PF.PhysicalScalar whose value is mutable but whose physical units are not.
2. *my_data* is an instance of type MyData, which is where the user supplies their data to be fit by their model.

## Methods

### Solver

```julia
solve!(my_model::MyModel) = solve!(my_model.my_parameters::MyParameters, my_model::MyModel)
```
> The user must write their own function `solve!(my_model.my_parameters, my_model)`. The compiler will then use multiple dispatch on my_model.my_parameters to select the correct implementation of solve! at runtime.

> This method solves a model using the time and control data supplied within fields my_model.my_data.time and my_model.my_data.control, placing the model's predicted response into the field my_model.my_data.response_mod.

# Template

1. First, call, e.g., the constructor 
```julia
my_data = GA.MyData(experiments,
                    data_pairs,
                    data_points,
                    isThermostatic,
                    time,
                    control,
                    response_exp)
```
to create an instance of MyData, wherein
> experiments::UInt8
> data_pairs::Vector{UInt8}
> data_points::Vector{UInt16}
> isThermostatic::Vector{Bool}
> time::Vector{PF.ArrayOfPhysicalScalars}
> control::Vector{Vector{PF.ArrayOfPhysicalScalars}}
> response_exp::Vector{Vector{PF.ArrayOfPhysicalScalars}}

The above arrays are to be created and populated with the user's data so that they index as:

Arrays *data_pairs*, *data_points* and *isThermostatic* index as [i], where
> `i ∈ [1, experiments]`.

Whenever an experiment is quasistatic, i.e., whenever isThermostatic[i] = true, array *time* will index as [i][], where
> `i ∈ [1, experiments]`
viz.,
> `time[<static experiment>] = PF.ArrayOfPhysicalScalars(0, PF.DIMENSIONLESS)`
Otherwise, whenever an experiment is dynamic, i.e., whenever isThermostatic[i] = false, array *time* will index as [i][j], where
> `i ∈ [1, experiments]`, `j ∈ [1, data_points[i]]`.
viz.,
> `time[<dynamic experiment>] = PF.ArrayOfPhysicalScalars(data_points[<dynamic experiment>], <units>)`

Arrays *control*, *response_exp* and *response_mod* index as [i][j][k], where
> `i ∈ [1, experiments]`, `j ∈ [1, data_pairs[i]]` and `k ∈ [1, data_points[i]]`, 
> with `[i][j][:]` having the same physical units for each fixed i,j.

2. Second, create a type that holds your model's parameters. For example, consider the template:
```julia
> struct MyParameters{T::PF.PhysicalScalar} <: Parameters
>    # Enter parameters as instances of type `PF.PhysicalScalar`,
>    # where the value of each scalar is mutable, but its name and units are not.
>   ⋮
>    # internal constructor
>    function MyParameters(::Type{T}, …)
>       new{T}(…)
>    end
> end
where … is replaced by the model's parameters, e.g., … would imply a::T for a model with a single parameter named *a*.

3. Now, using your data and model parameters, create your model via
```julia
> struct MyModel{::Type{MyParameters <: Parameters}}
>    my_parameters::MyParameters    # A struct comprised of any number of PhysicalScalar fields.
>    my_data::MyData
> end
my_model = GA.MyModel{MyParameters}(my_parameters::MyParameters, my_data::GA.MyData)
```

At this point, one must write a solver for their model, which is to be called via
```julia
GA.solve!(::Type{MyParameters}, my_model::GA.MyModel)
```
> whose solutions are to be placed into the array `my_model.my_data.response_mod`.

This solver should have a structure that looks like:
```julia
function GA.solve!(::Type{MyParameters}, my_model::GA.MyModel)
    # Type MyParameters allows Julia to select solve! via multiple dispatch.
    for exp in 1:my_model.my_data.experiments
        for pair in 1:my_model.my_data.data_pairs[exp]
            for point in 1:my_model.my_data.data_points[exp]
                y = _my_solve(my_model; exp, pair, point)
                my_model.my_data.response_mod[exp][pair][point] = y
            end
        end
    end
    return nothing
end # GA.solve!
```
> where it is important that one creates a function `GA.solve!`, not just `solve!`.

This general solver calls a model specific solver, e.g.,
```julia
function _my_solver(my_model::GA.MyModel; 
                    exp::UInt8, pair::UInt8, point::UInt16)::PF.PhysicalScalar
    # Write your solver for 
    #    y = f(my_model; exp, pair, point)
    # where f is what you're writing here, which may solve, e.g., a function, 
    # a differential equation, an integral equation, etc., given arguments:
    # 1. my_model is the user's model,
    # 2. exp denotes the experiment,
    # 3. pair denotes a conjugate pairing for this experiment, and
    # 4. point specifies a data point along its solution path.
    # With this information, the user can write a solver that solves for
    # 5. y is the response or output predicted by the model.
    # A model is said to be static if it does not depend upon time; 
    # otherwise, the model is said to be dynamic, with time being
    # stored in the array: my_model.my_data.time. This is tested via
    if my_model.my_data.isThermostatic[exp]
        y = …  # Solve using a static solver.
    else
        y = …  # Solve using a dynamic solver.
    end
    return y
end # _my_solver
```
"""
struct MyModel
    my_objective_fn::Function
    my_parameters::Parameters    # A struct comprised of any number of PhysicalScalar fields.
    my_data::MyData
    # constructors
    function MyModel(my_parameters::MyParameters, my_data::MyData)
        new(my_parameters, my_data)
    end
    
    function MyModel(my_objective_fn::Function,
                     my_parameters::Parameters,
                     my_data::MyData)
        new(my_objective_fn, my_parameters, my_data)
    end
end

# Methods

# The user must create their own procedure that solves their model according
# to the interface listed below, i.e., the user must write their own function 
#    solve!(my_model.my_parameters, my_model). 
# See the examples directory for illustrations as to how to accomplish this. 
# Multiple dispatch, according to the arguments of solve!, determines the model to be run.

solve!(my_model::MyModel) = solve!(my_model.my_parameters, my_model)

#=
The following commentary was taken from url address:
https://discourse.julialang.org/t/composition-and-inheritance-the-julian-way/11231/135
It is useful in helping to understand the logic that is being used here.

Here's an example of how multiple dispatch interacts with inheritance of fields
and behaviors using composition.  Object has some fields and behaviors of its
own, and behaviors and even fields from Style objects.  These influence the
results of some_function using multiple dispatch.

abstract type Style end
struct StyleA <: Style end
struct StyleB <: Style
    val::Int
end

struct Object{S}
    style::S
    val::Bool
end

some_function(o::Object) = some_function(o.style, o)
some_function(::StyleA, o::Object) = o.val
some_function(t::StyleB, o) = t.val > 0

This function could be defined as a fallback for a new StyleC without any
changes to Object

some_function(c::StyleC, o) = c.val^2 > 10

And by using StyleC() as your style in Object will give you StyleC behaviors.
But you could additionally write a method to dispatch on both and handle the
interaction.

(if you're still wondering why, now think about adding another composed object
and dispatch for combinations of it and Style, and how you would just add
another argument to some_function and define a few methods, and it will work
and extend to whatever complexity of inheritance you need…)
=#
