# A variety of functions that are useful when using a genetic algorithm for parameterization.

# Norms obey: 0 ≤ ∥x∥∞ ≤ ∥x∥₂ ≤ ∥x∥₁ ≤ √n ∥x∥₂ ≤ n ∥x∥∞ < ∞.

"""
The L₁ norm of a vector.
    L₁(x) = ∥x∥₁ = ∑ᵢ₌₁ⁿ |xᵢ|
"""
function L₁(x::PF.ArrayOfPhysicalScalars)::PF.PhysicalScalar
    zeroV = zeros(Float64, x.array.len)
    norm  = StatsBase.L1dist(x.array.vec, zeroV)
    units = x.units
    return PF.PhysicalScalar(norm, units)
end # L₁
    
"""
The L₂ norm of a vector.
    L₂(x) = ∥x∥₂ = √(∑ᵢ₌₁ⁿ |xᵢ|²)
"""
function L₂(x::PF.ArrayOfPhysicalScalars)::PF.PhysicalScalar
    zeroV = zeros(Float64, x.array.len)
    norm  = StatsBase.L2dist(x.array.vec, zeroV)
    units = x.units
    return PF.PhysicalScalar(norm, units)
end # L₂

"""
The L∞ norm of a vector.
    L∞(x) = ∥x∥∞ = max_{1≤i≤n} |xᵢ|
"""
function L∞(x::PF.ArrayOfPhysicalScalars)::PF.PhysicalScalar
    zeroV = zeros(Float64, x.array.len)
    norm  = StatsBase.Linfdist(x.array.vec, zeroV)
    units = x.units
    return PF.PhysicalScalar(norm, units)
end # L∞

"""
The L₁ norm of a distance.
    L₁(x,y) = ∥x-y∥₁ = ∑ᵢ₌₁ⁿ |xᵢ-yᵢ|
"""
function L₁(x::PF.ArrayOfPhysicalScalars, y::PF.ArrayOfPhysicalScalars)::PF.PhysicalScalar
    if x.units == y.units
        units = x.units
    else
        error("The physical units of vectors x and y must be the same to compute L₁(x,y).")
    end
    if x.array.len == y.array.len
        norm = StatsBase.L1dist(x.array.vec, y.array.vec)
    else
        error("The lengths of vectors x and y must be the same to compute L₁(x,y).")
    end
    return PF.PhysicalScalar(norm, units)
end # L₁

"""
The L₂ norm of a distance.
    L₂(x,y) = ∥x-y∥₂ = √(∑ᵢ₌₁ⁿ |xᵢ-yᵢ|²) 
"""
function L₂(x::PF.ArrayOfPhysicalScalars, y::PF.ArrayOfPhysicalScalars)::PF.PhysicalScalar
    if x.units == y.units
        units = x.units
    else
        error("The physical units of vectors x and y must be the same to compute L₂(x,y).")
    end
    if x.array.len == y.array.len
        norm = StatsBase.L2dist(x.array.vec, y.array.vec)
    else
        error("The lengths of vectors x and y must be the same to compute L₂(x,y).")
    end
    return PF.PhysicalScalar(norm, units)
end # L₂
    
"""
The L∞ norm of a distance.
    L∞(x,y) = ∥x-y∥∞ = max_{1≤i≤n} |xᵢ-yᵢ|
"""
function L∞(x::PF.ArrayOfPhysicalScalars, y::PF.ArrayOfPhysicalScalars)::PF.PhysicalScalar
    if x.units == y.units
        units = x.units
    else
        error("The physical units of vectors x and y must be the same to compute L∞(x,y).")
    end
    if x.array.len == y.array.len
        norm = StatsBase.Linfdist(x.array.vec, y.array.vec)
    else
        error("The lengths of vectors x and y must be the same to compute L∞(x,y).")
    end
    return PF.PhysicalScalar(norm, units)
end # L∞

# basic statistics

"""
The sample mean or average value of a vector of samples, i.e., the first standardized moment.
     ̄x = 1/n ∑ᵢ₌₁ⁿ xᵢ
"""
function mean(x::PF.ArrayOfPhysicalScalars)::PF.PhysicalScalar
    if x.array.len < 1
        error("Vectors must have a length ≥ 1 to compute their mean value.")
    end
    statistic = Statistics.mean(x.array.vec)
    units = x.units
    return PF.PhysicalScalar(statistic, units)
end # mean

"""
The sample median is that value at the midspan of an ordered array of samples.
"""
function median(x::PF.ArrayOfPhysicalScalars)::PF.PhysicalScalar
    if x.array.len < 1
        error("Vectors must have a length ≥ 1 to compute their median value.")
    end
    statistic = Statistics.median(x.array.vec)
    units = x.units
    return PF.PhysicalScalar(statistic, units)
end # median

"""
The sample standard deviation for a vector of samples, i.e., square root of the second standardized moment.
    σ = √(1/(n-1) ∑ᵢ₌₁ⁿ (xᵢ - ̄x)²)
"""
function stdDev(x::PF.ArrayOfPhysicalScalars)::PF.PhysicalScalar
    if x.array.len < 2
        error("Vectors must have a length ≥ 2 to compute their standard deviation.")
    end
    statistic = Statistics.std(x.array.vec)
    units = x.units
    return PF.PhysicalScalar(statistic, units)
end # stdDev

"""
The sample variance for a vector of samples, i.e., the second standardized moment.
    σ² = 1/(n-1) ∑ᵢ₌₁ⁿ (xᵢ - ̄x)²
"""
function variance(x::PF.ArrayOfPhysicalScalars)::PF.PhysicalScalar
    if x.array.len < 2
        error("Vectors must have a length ≥ 2 to compute their variance.")
    end
    statistic = Statistics.std(x.array.vec)
    units = x.units
    return PF.PhysicalScalar(statistic^2, units+units)
end # variance

# Pearson's dimensionless moments for a statistical sampling.

"""
First moment of a data sampling.
"""
function firstMoment(x::PF.ArrayOfPhysicalScalars)::Real
    return 1.0
end # firstMoment

"""
Second moment of a data sampling, a.k.a. the coefficient of variation. It is the standard deviation divided by the mean.
"""
function secondMoment(x::PF.ArrayOfPhysicalScalars)::Real
    return Statistics.std(x.array.vec) / Statistics.mean(x.array.vec)
end # secondMoment

"""
Third moment of a data sampling, a.k.a. the skewness. Skewness is a measure of how much a distribution skews right (positive) or left (negative) relative to a normal distribution.
"""
function thirdMoment(x::PF.ArrayOfPhysicalScalars)::Real
    return StatsBase.skewness(x.array.vec)
end # thirdMoment

"""
Fourth moment of a data sampling, a.k.a. the kurtosis. Kurtosis is a measure of the potential for catastropic tail events occuring in a distribution. A normal distribution has kurtosis = 3. A kurtosis > 3 is more peaked than a normal distribution, while a kurtosis < 3 is less peaked than a normal distribution.
"""
function fourthMoment(x::PF.ArrayOfPhysicalScalars)::Real
    return 3 + StatsBase.kurtosis(x.array.vec)
end # fourthMoment

"""
Skewness, the third standardized moment γ₁, 
    γ₁ = 3(mean - median) / standard deviation
is a measure of the asymmetry of a sampling around its mean. It asks: Which way do the data lean? A positive value means the right tail is longer; a negative value means the left tail is longer; zero means the sampling is symmetric. A skewness value between −0.5 and +0.5 is generally considered approximately symmetric. Values between ±0.5 and ±1.0 indicate moderate skewness. Values beyond ±1.0 indicate substantial skewness, thereby affecting how one should interpret the mean.
"""
function skewness(x::PF.ArrayOfPhysicalScalars)::Real
    return StatsBase.skewness(x.array.vec)
end # skewness

"""
Kurtosis, the fourth standardized moment β₂, measures how heavy or light the tails of a sampling are relative to a normal distribution. It asks: How extreme are the extremes? It measures tail weight—how often the sampling produces values far from the mean. A positive excess kurtosis means outliers are more common than in a normal distribution; a negative value means they are rarer. Excess kurtosis translates kurtosis so that 0 aligns with a normal distribution, which has kurtosis = 3. 
"""
function excessKurtosis(x::PF.ArrayOfPhysicalScalars)::Real
    return StatsBase.kurtosis(x.array.vec)
end # excessKurtosis

# correlation statistics

"""
Chatterjee's ξ correlation coefficient is used to test for cause and effect.
"""
function x_causes_y(x::PF.ArrayOfPhysicalScalars, y::PF.ArrayOfPhysicalScalars)::Bool
    # Use the ξ statistic (from Xicor.jl) to test for cause and effect.
    ξxy = Xicor.xicor(x.array.vec, y.array.vec)
    ξyx = Xicor.xicor(y.array.vec, x.array.vec)
    if ξxy > ξyx
        return true
    else
        return false
    end
end # x_causes_y

"""
Pearson's linear correlation coefficient measures the direction and strength of association described by a linear relationship between two variables, e.g., experimental response vs. model response. Denoted as r ∈ [-1, 1]: 1 implies a perfect linear correlation oriented in the positive direction; 0 implies no correlation; and -1 implies a perfect linear correlation oriented in the negative direction.
"""
function PearsonCorrCoef(x::PF.ArrayOfPhysicalScalars,
                         y::PF.ArrayOfPhysicalScalars)::Real
    if x.array.len == y.array.len
        coef = StatsBase.cor(x.array.vec, y.array.vec)
    else
        error("The lengths of vectors x and y in a call to PearsonCorrCoef must be the same.")
    end
    return coef
end # PearsonCorrCoef
            
"""
Spearman's rank correlation coefficient measures the direction and strength of association described by a monotonic relationship between two variables, e.g., experimental response vs. model response. Denoted as ρ ∈ [-1, 1]: 1 implies a perfect monotonic correlation oriented in the positive direction; 0 implies no monotonic correlation; and -1 implies a perfect monotonic correlation in the negative direction.
"""
function SpearmanRankCorrCoef(x::PF.ArrayOfPhysicalScalars,
                          y::PF.ArrayOfPhysicalScalars)::Real
    if x.array.len == y.array.len
        coef = StatsBase.corspearman(x.array.vec, y.array.vec)
    else corspearman
        error("The lengths of vectors x and y in a call to SpearmanRankCorrCoef must be the same.")
    end
    return coef
end # SpearmanRankCorrCoef

"""
Kendall's rank correlation coefficient measures the direction and strength of an ordinal association between two variables, e.g., experimental response vs. model response. It determines whether two variables may be regarded as statistically dependent. Denoted as τ ∈ [-1, 1]: 1 implies a perfect ordinal correlation in the positive direction; 0 implies no ordinal correlation, e.g., random values; and -1 implies a perfect ordinal correlation in the negative direction.
"""
function KendallRankCorrCoef(x::PF.ArrayOfPhysicalScalars,
                         y::PF.ArrayOfPhysicalScalars)::Real
    if x.array.len == y.array.len
        coef = StatsBase.corkendall(x.array.vec, y.array.vec)
    else
        error("The lengths of vectors x and y in a call to KendallRankCorrCoef must be the same.")
    end
    return coef
end # KendallRankCorrCoef
