# Generate documentation with this command:
# julia --project=docs -e 'using Pkg; Pkg.instantiate()'
# julia --project=docs docs/make.jl

using Documenter
using SSHT

makedocs(; sitename="SSHT", format=Documenter.HTML(; edit_link="main"), modules=[SSHT])

deploydocs(; repo="github.com/eschnett/SSHT.jl.git", devbranch="main", push_preview=true)
