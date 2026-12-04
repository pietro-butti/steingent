
# Start test script
using BDIO
using Test

println("Test [test1.jl]")
@time @test include("test1.jl")

println("Test [test2.jl]")
@time @test include("test2.jl")

println("Test [test3.jl]")
@time @test include("test3.jl")
