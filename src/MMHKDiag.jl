module MMHKDiag

# Keep imports/exports/includes in separate files
include("imports.jl")
include("exports.jl")

# Load the implementation files after the public surface is declared.
include("includes.jl")

end
