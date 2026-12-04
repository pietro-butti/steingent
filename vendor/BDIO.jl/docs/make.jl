using Documenter, BDIO

makedocs(modules=[BDIO], doctest=true,
         sitename = "BDIO meets Julia",
         repo = "https://gitlab.ift.uam-csic.es/alberto/bdio.jl")

deploydocs(deps   = Deps.pip("mkdocs", "python-markdown-math"),
           repo = "gitlab.ift.uam-csic.es/alberto/bdio.jl")

