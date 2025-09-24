using NBR6123
using Documenter

DocMeta.setdocmeta!(NBR6123, :DocTestSetup, :(using NBR6123); recursive=true)

makedocs(;
    modules=[NBR6123],
    authors="= <pjabardo@ipt.br> and contributors",
    sitename="NBR6123.jl",
    format=Documenter.HTML(;
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
    ],
)
