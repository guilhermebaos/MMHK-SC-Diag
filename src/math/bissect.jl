"""
Find a root of the function `func` within the interval `[a, b]` using the bisection method.

### Arguments
- `func::Function`: The continuous function to evaluate.
- `a::Real`, `b::Real`: The lower and upper bounds of the search interval.
- `err::Real`: The error threshold used as stopping criterion.
- `maxI::Int`: The maximum number of iterations allowed before throwing an error.
- `mult::Bool`: If `true`, uses a multiplicative (relative) error; if `false`, uses an additive (absolute) error.

### Returns
- `Real`: An approximate solution to f(x) = 0 with error `err`.

### Errors
- `ArgumentError`: Thrown if no sign change is detected within the sub-interval or if `maxI` is exceeded.
"""
function bissect(func::Function, a::Real, b::Real, err::Real; maxI::Int = 200, mult::Bool=false, miniEps::Real=0.0)::Real

    # Evaluate on the edges
    fa, fb = func(a), func(b)

    # Check for exact zeros on the boundaries
    if iszero(fa)
        return float(a)
    elseif iszero(fb)
        return float(b)
    end

    # Validate initial bracket
    if signbit(fa) == signbit(fb)
        throw(ArgumentError("The interval [$a, $b] does not bracket a root: f(a) = $fa, f(b) = $fb."))
    end
    
    for i in 1:maxI
        # Safe midpoint computation
        c = a + (b - a) / 2
        fc = func(c)

        # Check if we hit an exact root
        if iszero(fc)
            return c
        end

        # Update bracket using signbit
        if signbit(fa) != signbit(fc)
            b, fb = c, fc
        else
            a, fa = c, fc
        end

        # Compute half-interval width
        half_width = (b - a) / 2

        # Convergence check (relative error)
        tol = mult ? (err * abs(c) + miniEps) : err
        if half_width <= tol
            return a + half_width
        end
    end

    # Maximum number of iterations exceeded
    throw(ArgumentError("The root cannot be found to the desired precision in less than maxI = $maxI iterations."))
end
