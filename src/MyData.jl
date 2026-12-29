"""
This data structure, for which the user is responsible, is where the actual data reside that are to be used to fit parameters belonging to the user's model.

To simplify this help, we use the alias
```julia
import
    PhysicalFields as PF
```

# MyData

```julia
struct MyData
    experiments::UInt8
    data_pairs::Vector{UInt8}
    data_points::Vector{UInt16}
    # independent variable
    isThermostatic::Vector{Bool}
    time::Vector{PF.ArrayOfPhysicalScalars}
    # conjugate variables
    control::Vector{Vector{PF.ArrayOfPhysicalScalars}}
    response_exp::Vector{Vector{PF.ArrayOfPhysicalScalars}}
    response_mod::Vector{Vector{PF.ArrayOfPhysicalScalars}}
end
```
where an ArrayOfPhysicalScalars is an array of physical scalars wherein each scalar in the array has the same physical units. (In contrast, a VectorOfPhysicalScalars is an array of physical scalars wherein each scalar in the array may have its own set of physical units.)

Here
1. *experiments* specifies the number of distinct experiments run. For example, one experiment could have been done in 1D, while a second experiment could have been done in 2D.
2. *data_pairs* specifies the number of conjuage pairs, i.e., (input, output), (control, response), (cause, effect), … with like pairings being monitored in each experiment. Examples of thermodynamic conjugate pairs include (temperature, entropy), (pressure, volume), (chemical potential, particle number), etc.
3. *data_points* specifies the number of data points recorded per experiment over the specified set of data pairs relevant to each experiment.
4. *isThermostatic*[experiment] will be *true* whenever control, not time, is the independent variable (IV). In contrast, *isThermostatic*[experiment] will be *false* whenever time is the independent variable, with control being a function of time.
5. *time*[experiment] is to be an ordered sequence of moments (the independent variable of a dynamic experiment), one instance for each datum point in each experiment run. In contrast, *time*[experiment] is to be a dimensionless array for each quasistatic experiment run.
6. *control* contains an array of scalar fields (values with physical units) quantifying the control variable of a conjugate pairing at each datum point in each experiment run. These data will provide input into an user's model (an instance of MyModel) when the model is being solved.
7. *response_exp* contains an array of scalar fields (values with physical units) for the experimental response variable (subject to its control variable, and possibly time) of a conjugate pairing at each datum point in each experiment run.
8. *response_mod* contains a model's response subject to its control variable, and possibly time. Their values are to be filled in by the solver whose histories, for many classes of model, are needed in order to advance a solution. These theoretical responses will be contrasted with their experimental counterparts in order to assess a model's error, and as such, its goodness of fit.

Arrays *data_pairs*, *data_points* and *isThermostatic* index as [i], where
> `i ∈ [1, experiments]`.

Array *time*, whenever an experiment is dynamic, indexes as [i][j], where
> `i ∈ [1, experiments]`, `j ∈ [1, data_points[i]]`
otherwise, whenever an experiment is quasistatic, *time* indexes as [i][].

Arrays *control*, *response_exp* and *response_mod* index as [i][j][k], where
> `i ∈ [1, experiments]`, `j ∈ [1, data_pairs[i]]` and `k ∈ [1, data_points[i]]`, 
> with `[i][j][:]` having the same physical units for each fixed i,j.

## Constructors

The constructor typically used by a user is
```julia
my_data = MyData(experiments::UInt8,
                 data_pairs::Vector{UInt8},
                 data_points::Vector{UInt16},]
                 time::Vector{PF.ArrayOfPhysicalScalars},
                 control::Vector{Vector{PF.ArrayOfPhysicalScalars}},
                 response_exp::Vector{Vector{PF.ArrayOfPhysicalScalars}})
```

while the constructor used, e.g., by JSON, is
```julia
my_data = MyData(experiments::UInt8,
                 data_pairs::Vector{UInt8},
                 data_points::Vector{UInt16},
                 isThermostatic::Vector{Bool},
                 time::Vector{PF.ArrayOfPhysicalScalars},
                 control::Vector{Vector{PF.ArrayOfPhysicalScalars}},
                 response_exp::Vector{Vector{PF.ArrayOfPhysicalScalars}},
                 response_mod::Vector{Vector{PF.ArrayOfPhysicalScalars}})
```

# Operators and methods
 
`==`, `≠`, `≈`, `copy`, `toFile` and `fromFile`.
    
## Some predefined objective funtions for establishing fitness

`L₁ObjFn`, `L₂ObjFn`, `L∞ObjFn`, `L₁ObjPowerFn`, `L₂ObjPowerFn` and `L∞ObjPowerFn`.
"""
struct MyData
    experiments::UInt8
    data_pairs::Vector{UInt8}
    data_points::Vector{UInt16}
    # independent variable
    isThermostatic::Vector{Bool}
    time::Vector{PF.ArrayOfPhysicalScalars}
    # dependent variables
    control::Vector{Vector{PF.ArrayOfPhysicalScalars}}
    response_exp::Vector{Vector{PF.ArrayOfPhysicalScalars}}
    response_mod::Vector{Vector{PF.ArrayOfPhysicalScalars}}

    # constructors

    function MyData(experiments::UInt8,
                    data_pairs::Vector{UInt8},
                    data_points::Vector{UInt16},
                    time::Vector{PF.ArrayOfPhysicalScalars},
                    control::Vector{Vector{PF.ArrayOfPhysicalScalars}},
                    response_exp::Vector{Vector{PF.ArrayOfPhysicalScalars}})
        # Verify inputs.
        if experiments == 0
            error("Number of experiments must be positive.")
        end
        if (length(data_pairs)     ≠ experiments ||
            length(data_points)    ≠ experiments ||
            length(time)           ≠ experiments ||
            length(control)        ≠ experiments ||
            length(response_exp)   ≠ experiments)
            msg = "Vector lengths must equal the number of experiments."
            throw(DimensionMismatch(msg))
        end
        
        isThermostatic = Vector{Bool}(undef, experiments)
        for exp in 1:experiments
            if time[exp].array.len == 0
                isThermostatic[exp] = true
            elseif time[exp].array.len == data_points[exp]
                isThermostatic[exp] = false
            else
                msg = "Length of time["
                msg = string(msg, PF.toString(exp), "] must equal either 0 (static case)\n")
                msg = string(msg, "or the number of experimental data points ")
                msg = string(msg, , PF.toString(data_points[exp]), " (dynamic case).")
                throw(DimensionMismatch(msg))
            end
            pairs = data_pairs[exp]
            if length(control[exp]) ≠ pairs || length(response_exp[exp]) ≠ pairs
                msg = "The number of conjugate pairs were not equal "
                msg = string(msg, "for experiment ", PF.toString(exp), ".")
                throw(DimensionMismatch(msg))
            end
            for pair in 1:pairs
                if !(isThermostatic[exp])
                    if (time[exp].array.len ≠ control[exp][pair].array.len ||
                        time[exp].array.len ≠ response_exp[exp][pair].array.len)
                        msg = "Time was not compatible with the control and/or response data\n"
                        msg = string(msg, "of experiment ", PF.toString(exp))
                        msg = string(msg, " for conjugate pair ", PF.toString(pair), ".")
                        throw(DimensionMismatch(msg))
                    end
                    points = data_points[exp]
                    for point in 2:points
                        if time[exp][point] ≤ time[exp][point-1]
                            msg = "Time must increase monotonically in experiment "
                            msg = string(msg, PF.toString(exp), ".")
                            error(msg)
                        end
                    end
                end
            end
        end
        
        # Use the ξ statistic (from xicor.jl) to test for cause and effect.
        for exp in 1:experiments
            pairs = data_pairs[exp]
            for pair in 1:pairs
                x = control[exp][pair]       # suposed cause
                y = response_exp[exp][pair]  # suposed effect
                if !(x_causes_y(x, y))
                    println()
                    println("WARNING: According to Chatterjee's ξ statistic,")
                    println("your cause and effect are likely reversed")
                    print("for conjugate pair ", PF.toString(pair))
                    println(" in experiment ", PF.toString(exp), ".")
                end
            end
        end
        
        # Create a vector that will hold the model's responses.
        response_mod = Vector{Vector{PF.ArrayOfPhysicalScalars}}(undef, experiments)
        for exp = 1:experiments
            pairs  = data_pairs[exp]
            points = data_points[exp]
            response_mod[exp] = Vector{PF.ArrayOfPhysicalScalars}(undef, pairs)
            for pair = 1:pairs
                units = response_exp[exp][pair].units
                response_mod[exp][pair] = PF.ArrayOfPhysicalScalars(points, units)
            end
        end

        new(experiments, data_pairs, data_points,
            isThermostatic, time, 
            control, response_exp, response_mod)
    end

    function MyData(experiments::UInt8,
                    data_pairs::Vector{UInt8},
                    data_points::Vector{UInt16},
                    isThermostatic::Vector{Bool},
                    time::Vector{PF.ArrayOfPhysicalScalars},
                    control::Vector{Vector{PF.ArrayOfPhysicalScalars}},
                    response_exp::Vector{Vector{PF.ArrayOfPhysicalScalars}},
                    response_mod::Vector{Vector{PF.ArrayOfPhysicalScalars}})
        # Verify inputs.
        if experiments == 0
            error("Number of experiments must be positive.")
        end
        if (length(data_pairs)     ≠ experiments ||
            length(data_points)    ≠ experiments ||
            length(isThermostatic) ≠ experiments ||
            length(time)           ≠ experiments ||
            length(control)        ≠ experiments ||
            length(response_exp)   ≠ experiments ||
            length(response_mod)   ≠ experiments)
            msg = "Vector lengths must equal the number of experiments."
            throw(DimensionMismatch(msg))
        end
        for exp in 1:experiments
            if isThermostatic[exp]
                if time.array.len ≠ 0
                    msg = string("Experiment ", PF.toString(exp), " is quasistatic;\n")
                    msg = string(msg, "therefore, the length of time[", PF.toString(exp))
                    msg = string(msg, "] must be 0.")
                    throw(DimensionMismatch(msg))
                end
            else
                points = data_points[exp]
                if time[exp].array.len ≠ points
                    msg = string("Experiment ", PF.toString(exp), " is dynamic;\n")
                    msg = string(msg, "therefore, the length of time[", PF.toString(exp))
                    msg = string(msg, "] must equal the number of data_points[")
                    msg = string(msg, PF.toString(exp), "].")
                    throw(DimensionMismatch(msg))
                end
                for point in 2:points
                    if time[exp][point] ≤ time[exp][point-1]
                        msg = "Time must increase monotonically in experiment "
                        msg = string(msg, PF.toString(exp), ".")
                        error(msg)
                    end
                end
            end
            pairs = data_pairs[exp]
            if (length(control[exp])      ≠ pairs ||
                length(response_exp[exp]) ≠ pairs ||
                length(response_mod[exp]) ≠ pairs)
                msg = "The number of conjugate pairs "
                msg = string(msg, "were not consistent for experiment ", PF.toString(exp), ".")
                throw(DimensionMismatch(msg))
            end
            points = data_points[exp]
            for pair in 1:pairs
                if (control[exp][pair].array.len      ≠ points ||
                    response_exp[exp][pair].array.len ≠ points ||
                    response_mod[exp][pair].array.len ≠ points)
                msg = "The number of control and response variables were not equal\n"
                msg = string(msg, "for conjugate pair ", PF.toString(pair))
                msg = string(msg, " of experiment ", PF.toString(exp), ".")
                throw(DimensionMismatch(msg))
            end
        end
        
        # Use the ξ statistic (from xicor.jl) to test for cause and effect.
        for exp in 1:experiments
            pairs = data_pairs[exp]
            for pair in 1:pairs
                x = control[exp][pair]       # suposed cause
                y = response_exp[exp][pair]  # suposed effect
                if !(x_causes_y(x, y))
                    println()
                    println("WARNING: According to Chatterjee's ξ statistic,")
                    println("your cause and effect are likely reversed")
                    print("for conjugate pair ", PF.toString(pair))
                    println(" in experiment ", PF.toString(exp), ".")
                end
            end
        end
        
        new(experiments, data_pairs, data_points, 
            isThermostatic, time,
            control, response_exp, response_mod)
    end
end # MyData

# operators

function Base.:(==)(data_left::MyData, data_right::MyData)::Bool
    if data_left.experiments ≠ data_right.experiments
        return false
    end
    experiments = data_left.experiments
    for exp in 1:experiments
        if data_left.data_pairs[exp] ≠ data_right.data_pairs[exp]
            return false
        end
        if data_left.data_points[exp] ≠ data_right.data_points[exp]
            return false
        end
        if data_left.isThermostatic[exp] ≠ data_right.isThermostatic[exp]
            return false
        end
        if data_left.time[exp].array.len ≠ data_right.time[exp].array.len
            return false
        end
        pairs  = data_left.data_pairs[exp]
        points = data_left.data_points[exp]
        for pt in 1:points
            if data_left.time[exp][pt] ≠ data_right.time[exp][pt]
                return false
            end
        end
        for pair in 1:pairs
            for pt in 1:points
                if data_left.control[exp][pair][pt] ≠ data_right.control[exp][pair][pt]
                    return false
                end
                if data_left.response_exp[exp][pair][pt] ≠ data_right.response_exp[exp][pair][pt]
                    return false
                end
                if data_left.response_mod[exp][pair][pt] ≠ data_right.response_mod[exp][pair][pt]
                    return false
                end
            end
        end
    end
    return true
end # ==

function Base.:≠(data_left::MyData, data_right::MyData)::Bool
    return !(data_left == data_right)
end # ≠

function Base.:≈(data_left::MyData, data_right::MyData)::Bool
    if data_left.experiments ≠ data_right.experiments
        return false
    end
    experiments = data_left.experiments
    for exp in 1:experiments
        if data_left.data_pairs[exp] ≠ data_right.data_pairs[exp]
            return false
        end
        if data_left.data_points[exp] ≠ data_right.data_points[exp]
            return false
        end
        if data_left.isThermostatic[exp] ≠ data_right.isThermostatic[exp]
            return false
        end
        if data_left.time[exp].array.len ≠ data_right.time[exp].array.len
            return false
        end
        pairs  = data_left.data_pairs[exp]
        points = data_left.data_points[exp]
        for pt in 1:points
            if !(data_left.time[exp][pt] ≈ data_right.time[exp][pt])
                return false
            end
        end
        for pair in 1:pairs
            for pt in 1:points
                if !(data_left.control[exp][pair][pt] ≈ data_right.control[exp][pair][pt])
                    return false
                end
                if !(data_left.response_exp[exp][pair][pt] ≈ data_right.response_exp[exp][pair][pt])
                    return false
                end
                if !(data_left.response_mod[exp][pair][pt] ≈ data_right.response_mod[exp][pair][pt])
                    return false
                end
            end
        end
    end
    return true
end # ≈

# methods
    
function Base.:(copy)(my_data::MyData)::MyData
    experiments    = UInt8(copy(my_data.experiments))
    data_pairs     = Vector{UInt8}(undef, experiments)
    data_points    = Vector{UInt16}(undef, experiments)
    isThermostatic = Vector{Bool}(undef, experiments)
    for exp in 1:experiments
        data_pairs[exp]     = UInt8(copy(my_data.data_pairs[exp]))
        data_points[exp]    = UInt16(copy(my_data.data_points[exp]))
        isThermostatic[exp] = copy(my_data.isThermostatic[exp])
    end
    time = Vector{PF.ArrayOfPhysicalScalars}(undef, experiments)
    for exp in 1:experiments
        if isThermostatic[exp]
            time[exp] = PF.ArrayOfPhyicalScalars(0, PF.DIMENSIONLESS)
        else # is dynamic
            units  = my_data.time[exp].units
            points = data_points[exp]
            time[exp] = PF.ArrayOfPhysicalScalars}(points, units)
            for pt in 1:points
                time[exp][pt] = PF.copy(my_data.time[exp][pt])
            end
        end
    end
    control      = Vector{Vector{PF.ArrayOfPhysicalScalars}}(undef, experiments)
    response_exp = Vector{Vector{PF.ArrayOfPhysicalScalars}}(undef, experiments)
    response_mod = Vector{Vector{PF.ArrayOfPhysicalScalars}}(undef, experiments)
    for exp in 1:experiments
        pairs  = data_pairs[exp]
        points = data_points[exp]
        control[exp]      = Vector{PF.ArrayOfPhysicalScalars}(undef, pairs)
        response_exp[exp] = Vector{PF.ArrayOfPhysicalScalars}(undef, pairs)
        response_mod[exp] = Vector{PF.ArrayOfPhysicalScalars}(undef, pairs)
        for pair in 1:pairs
            units                   = my_data.control[exp][pair].units
            control[exp][pair]      = PF.ArrayOfPhysicalScalars(points, units)
            units                   = my_data.response_exp[exp][pair].units
            response_exp[exp][pair] = PF.ArrayOfPhysicalScalars(points, units)
            units                   = my_data.response_mod[exp][pair].units
            response_mod[exp][pair] = PF.ArrayOfPhysicalScalars(points, units)
            for pt in 1:points
                control[exp][pair][pt]      = PF.copy(my_data.control[exp][pair][pt])
                response_exp[exp][pair][pt] = PF.copy(my_data.response_exp[exp][pair][pt])
                response_mod[exp][pair][pt] = PF.copy(my_data.response_mod[exp][pair][pt])
            end
        end
    end
    my_data = MyData(experiments, data_pairs, data_points,
                     isThermostatic, time, 
                     control, response_exp, response_mod)
    return my_data
end # copy

# Methods for storing and retrieving MyData to and from a file.

function toFile(my_data::MyData, json_stream::IOStream)
    if isopen(json_stream)
        (path, dotType) = splitext(string(typeof(my_data)))
        type = ""
        for i in 2:length(dotType)
            type = string(type, dotType[i])
        end
        PF.toFile(type, json_stream)
        PF.toFile(my_data.experiments, json_stream)
        PF.toFile(my_data.data_pairs, json_stream)
        PF.toFile(my_data.data_points, json_stream)
        PF.toFile(my_data.isThermostatic, json_stream)
        experiments = my_data.experiments
        for exp in 1:experiments
            PF.toFile(my_data.time[exp], json_stream)
            pairs = my_data.data_pairs[exp]
            for pair in 1:pairs
                PF.toFile(my_data.control[exp][pair], json_stream)
                PF.toFile(my_data.response_exp[exp][pair], json_stream)
                PF.toFile(my_data.response_mod[exp][pair], json_stream)
            end
        end
    else
        error("The supplied JSON stream is not open for writing out data.")
    end
    return nothing
end

function fromFile(::Type{MyData}, json_stream::IOStream)::MyData
    if isopen(json_stream)
        type = PF.fromFile(String, json_stream)
        if !(isEqual(type, "MyData"))
            error("Unknown type. Cannot be parsed from file.")
        end
        
        # Read in the dimensions of the problem.
        experiments    = PF.fromFile(UInt8, json_stream)
        data_pairs     = PF.fromFile(Vector{UInt8}, json_stream)
        data_points    = PF.fromFile(Vector{UInt16}, json_stream)
        isThermostatic = PF.fromFile(Vector{Bool}, json_stream)
        
        # Create the control and response vectors.
        time         = Vector{PF.ArrayOfPhysicalScalars}(undef, experiments)
        control      = Vector{Vector{PF.ArrayOfPhysicalScalars}}(undef, experiments)
        response_exp = Vector{Vector{PF.ArrayOfPhysicalScalars}}(undef, experiments)
        response_mod = Vector{Vector{PF.ArrayOfPhysicalScalars}}(undef, experiments)
        for exp in 1:experiments
            pairs = data_pairs[exp]
            control[exp]      = Vector{PF.ArrayOfPhysicalScalars}(undef, pairs)
            response_exp[exp] = Vector{PF.ArrayOfPhysicalScalars}(undef, pairs)
            response_mod[exp] = Vector{PF.ArrayOfPhysicalScalars}(undef, pairs)
        end
        
        # Populate these vector fields.
        for exp in 1:experiments
            time[exp] = PF.fromFile(PF.ArrayOfPhysicalScalars, json_stream)
            pairs = data_pairs[exp]
            for pair in 1:pairs
                control[exp][pair]      = PF.fromFile(PF.ArrayOfPhysicalScalars, json_stream)
                response_exp[exp][pair] = PF.fromFile(PF.ArrayOfPhysicalScalars, json_stream)
                response_mod[exp][pair] = PF.fromFile(PF.ArrayOfPhysicalScalars, json_stream)
            end
        end
    else
        error("The supplied JSON stream is not open for reading in data.")
    end
    
    my_data = MyData(experiments, data_pairs, data_points,
                     isThermostatic, time, 
                     control, response_exp, response_mod)
    return my_data
end

# A selection of objective functions

"""
Returns ∥Y-y∥₁ / ∥Y∥₁ where Y and y are vectors of the experimental and model responses, respectively.
"""
function L₁ObjFn(my_data::MyData)::Real
    points = 0
    for exp in 1:my_data.experiments
        points = points + my_data.data_points[exp]
    end
    
    objFn = 0.0
    for exp in 1:my_data.experiments
        ratio = my_data.data_points[exp] / points
        pairs = my_data.data_pairs[exp]
        for pair in 1:pairs
            response_exp = my_data.response_exp[exp][pair]
            response_mod = my_data.response_mod[exp][pair]
            thisϕ = L₁(response_exp, response_mod) / L₁(response_exp)
            objFn = objFn + (ratio / pairs) * PF.get(thisϕ)
        end
    end

    return objFn
end # L₁ObjFn

"""
Returns ∥Y-y∥₂ / ∥Y∥₂ where Y and y are vectors of the experimental and model responses, respectively.
"""
function L₂ObjFn(my_data::MyData)::Real
    points = 0
    for exp in 1:my_data.experiments
        points = points + my_data.data_points[exp]
    end
    
    objFn = 0.0
    for exp in 1:my_data.experiments
        ratio = my_data.data_points[exp] / points
        pairs = my_data.data_pairs[exp]
        for pair in 1:pairs
            response_exp = my_data.response_exp[exp][pair]
            response_mod = my_data.response_mod[exp][pair]
            thisϕ = L₂(response_exp, response_mod) / L₂(response_exp)
            objFn = objFn + (ratio / pairs) * PF.get(thisϕ)
        end
    end

    return objFn
end # L₂ObjFn

"""
Returns ∥Y-y∥∞ / ∥Y∥∞ where Y and y are vectors of the experimental and model responses, respectively.
"""
function L∞ObjFn(my_data::MyData)::Real
    points = 0
    for exp in 1:my_data.experiments
        points = points + my_data.data_points[exp]
    end
    
    objFn = 0.0
    for exp in 1:my_data.experiments
        ratio = my_data.data_points[exp] / points
        pairs = my_data.data_pairs[exp]
        for pair in 1:pairs
            response_exp = my_data.response_exp[exp][pair]
            response_mod = my_data.response_mod[exp][pair]
            thisϕ = L∞(response_exp, response_mod) / L∞(response_exp)
            objFn = objFn + (ratio / pairs) * PF.get(thisϕ)
        end
    end

    return objFn
end # L∞ObjFn

"""
Returns ∥xY-xy∥₁ / ∥xY∥₁ where x is a vector of the controlled values, while Y and y are vectors of the experimental and model responses, respectively.
"""
function L₁ObjPowerFn(my_data::MyData)::Real
    points = 0
    for exp in 1:my_data.experiments
        points = points + my_data.data_points[exp]
    end
    
    objFn = 0.0
    for exp in 1:my_data.experiments
        ratio = my_data.data_points[exp] / points
        pairs = my_data.data_pairs[exp]
        for pair in 1:pairs
            control   = my_data.control[exp][pair] 
            respExp   = my_data.response_exp[exp][pair]
            respMod   = my_data.response_mod[exp][pair]
            unitsCtrl = control.units
            unitsResp = respExp.units
            power_exp = MF.ArrayOfPhysicalScalars(my_data.data_points[exp], unitsCtrl+unitsResp)
            power_mod = MF.ArrayOfPhysicalScalars(my_data.data_points[exp], unitsCtrl+unitsResp)
            for pt in 1:my_data.data_points[exp]
                power_exp[pt] = control[pt] * respExp[pt]
                power_mod[pt] = control[pt] * respMod[pt]
            end
            thisϕ = L₁(power_exp, power_mod) / L₁(power_exp)
            objFn = objFn + (ratio / pairs) * PF.get(thisϕ)
        end
    end

    return objFn
end # L₁ObjPowerFn

"""
Returns ∥xY-xy∥₂ / ∥xY∥₂ where x is a vector of the controlled values, while Y and y are vectors of the experimental and model responses, respectively.
"""
function L₂ObjPowerFn(my_data::MyData)::Real
    points = 0
    for exp in 1:my_data.experiments
        points = points + my_data.data_points[exp]
    end
    
    objFn = 0.0
    for exp in 1:my_data.experiments
        ratio = my_data.data_points[exp] / points
        pairs = my_data.data_pairs[exp]
        for pair in 1:pairs
            control   = my_data.control[exp][pair] 
            respExp   = my_data.response_exp[exp][pair]
            respMod   = my_data.response_mod[exp][pair]
            unitsCtrl = control.units
            unitsResp = respExp.units
            power_exp = MF.ArrayOfPhysicalScalars(my_data.data_points[exp], unitsCtrl+unitsResp)
            power_mod = MF.ArrayOfPhysicalScalars(my_data.data_points[exp], unitsCtrl+unitsResp)
            for pt in 1:my_data.data_points[exp]
                power_exp[pt] = control[pt] * respExp[pt]
                power_mod[pt] = control[pt] * respMod[pt]
            end
            thisϕ = L₂(power_exp, power_mod) / L₂(power_exp)
            objFn = objFn + (ratio / pairs) * PF.get(thisϕ)
        end
    end

    return objFn
end # L₂ObjPowerFn

"""
Returns ∥xY-xy∥∞ / ∥xY∥∞ where x is a vector of the controlled values, while Y and y are vectors of the experimental and model responses, respectively.
"""
function L∞ObjPowerFn(my_data::MyData)::Real
    points = 0
    for exp in 1:my_data.experiments
        points = points + my_data.data_points[exp]
    end
    
    objFn = 0.0
    for exp in 1:my_data.experiments
        ratio = my_data.data_points[exp] / points
        pairs = my_data.data_pairs[exp]
        for pair in 1:pairs
            control   = my_data.control[exp][pair] 
            respExp   = my_data.response_exp[exp][pair]
            respMod   = my_data.response_mod[exp][pair]
            unitsCtrl = control.units
            unitsResp = respExp.units
            power_exp = MF.ArrayOfPhysicalScalars(my_data.data_points[exp], unitsCtrl+unitsResp)
            power_mod = MF.ArrayOfPhysicalScalars(my_data.data_points[exp], unitsCtrl+unitsResp)
            for pt in 1:my_data.data_points[exp]
                power_exp[pt] = control[pt] * respExp[pt]
                power_mod[pt] = control[pt] * respMod[tp]
            end
            thisϕ = L∞(power_exp, power_mod) / L∞(power_exp)
            objFn = objFn + (ratio / pairs) * PF.get(thisϕ)
        end
    end

    return objFn
end # L∞ObjPowerFn
