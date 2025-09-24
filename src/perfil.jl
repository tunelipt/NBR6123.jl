

using Interpolations
using Statistics

export AbstractAtmosphere, AbstractNeutralAtmosphere


export NBR6123Profile, S2, velocity, S3

abstract type AbstractAtmos end
abstract type AbstractNeutralAtmos <: AbstractAtmos end

const nbr_traj = Float64[3, 5, 10, 15, 20, 30, 45, 60, 120, 300, 600, 3600]
const nbr_cat = 1:5
const nbr_b  = [1.10 1.11 1.12 1.13 1.14 1.15 1.16 1.17 1.19 1.21 1.23 1.25
                1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00
                0.94 0.94 0.93 0.92 0.92 0.91 0.90 0.90 0.89 0.87 0.86 0.85
                0.86 0.85 0.84 0.83 0.83 0.82 0.80 0.79 0.76 0.73 0.71 0.68
                0.74 0.73 0.71 0.70 0.69 0.67 0.64 0.62 0.58 0.53 0.50 0.44]

const nbr_Fr = [1.00, 0.98, 0.95, 0.93, 0.90, 0.87, 0.84, 0.82, 0.77, 0.72, 0.69, 0.65]

const nbr_p = [0.060 0.065 0.070 0.075 0.075 0.080 0.085 0.085 0.090 0.095 0.095 0.100
               0.085 0.090 0.100 0.105 0.110 0.115 0.120 0.125 0.135 0.145 0.150 0.160
               0.100 0.105 0.115 0.125 0.130 0.140 0.145 0.150 0.160 0.175 0.185 0.200
               0.120 0.125 0.135 0.145 0.150 0.160 0.170 0.175 0.195 0.215 0.230 0.250
               0.150 0.160 0.175 0.185 0.190 0.205 0.220 0.230 0.255 0.285 0.310 0.350]

const nbr_z0 = [0.005, 0.07, 0.30, 1.0, 2.5]
const nbr_zg = [250.0, 300.0, 350.0, 420.0, 500.0]

struct NBR6123Profile{PF, BF,FF} <: AbstractNeutralAtmos
    "Velocidade básica do vento: velocidade de uma rajada de 3 s a 10 m acima de um terreno em campo aberto e plano, excedido uma vez em 50 anos (isopletas figura 1 da NBR 6123:2023"
    V0::Float64
    "Comprimento da rugosidade do terreno (m), tabela 5 de NBR 6123:2023"
    z0::Float64
    "Altura da camada limite (m), tabela 5 de NBR 6123:2023"
    zg::Float64
    "Aproximação do Expoente da lei potencial para diferentes tempos de rajada"
    p::PF
    "Aproximação da lei potencial para diferentes tempos de rajada"
    b::BF
    "Fator de rajada para diferentes tempos de rajada"
    Fr::FF
    "Limite mínimo e máximo das rajadas"
    tlims::Tuple{Float64,Float64}
end

"""
`NBR6123Profile(V0, z0=nothing, cat=2)`

Cria um objeto que calcula o perfil de velocidade para um dado terreno.

O terreno pode ser especificado pelo comprimento de rugosidade `z0` ou categoria
do terreno.  Caso o comprimento de rugosidade seja especificado, interpolação dos
dados é usada para aproximar os casos da norma (tabela A.1 da NBR 6123:2023).
"""
function NBR6123Profile(V0;z0=nothing, cat=2)
    logtraj = log10.(nbr_traj)
    frinterp = linear_interpolation(logtraj, nbr_Fr)
    
    # A variação de `b`, `p` com traj é muito grande. Vamos interpolar com log(traj)
    if isnothing(z0)
        # Categoria do terreno foi especificada
        if cat < 1 || cat > 5
            error("Categoria $cat inválida. Apenas 1-5 pode ser especificado")
        end
        
        binterp = linear_interpolation(logtraj, nbr_b[cat,:])
        pinterp = linear_interpolation(logtraj, nbr_p[cat,:])
        return NBR6123Profile(V0, nbr_z0[cat], nbr_zg[cat],
                              pinterp, binterp, frinterp, (3.0, 3600.0))
    end
    # Vamos limitar aos z0 da norma.
    if z0 <= nbr_z0[begin]
        return NBR6123Profile(V0, z0=nothing, cat=1)
    elseif z0 >= nbr_z0[end]
        return NBR6123Profile(V0, z0=nothing, cat=5)
    end

    # Interpolar os valores  de z0
    # Vamos achar faixa de z0
    idx = findfirst((>)(z0), nbr_z0)
    if isnothing(idx)
        error("Algum problema com z₀ = $z0 (m)")
    else
        ii = idx-1:idx
    end

    zsqrt = sqrt.(nbr_z0[ii])
    bi = nbr_b[ii,:]
    pi = nbr_p[ii,:]
    zsqrt0 = sqrt(z0)

    ϕ₂ = (zsqrt0 - zsqrt[1]) / (zsqrt[2] - zsqrt[1])
    ϕ₁ = 1 - ϕ₂
    b = ϕ₁ * bi[1,:] + ϕ₂ * bi[2,:]
    p = ϕ₁ * pi[1,:] + ϕ₂ * pi[2,:]
    
    binterp = linear_interpolation(logtraj, b)
    pinterp = linear_interpolation(logtraj, p)

    zg = 221.35 + 199.76*z0^0.3606 # Ajuste a partir da tabela da norma
    
    return NBR6123Profile(V0, z0, zg, pinterp, binterp, frinterp, (3.0,3600.0))
    
end

Base.show(io::IO, p::NBR6123Profile) = print(io, "NBR6123 Profile: z₀ = $(p.z0) m, V₀ = $(p.V0) m/s")

"""
`S2(p, z, traj)`

Cálcula o fator S₂ da NBR 6123:2023 (Anexo A) para diferentes alturas, perfis
de velocidade e intervalo de rajada.

## Argumentos
 * `p::NBR6123Profile` perfil de velocidade que já leva em consideração a rugosidade do terreno
 * `z` Altura em metros onde se quer calcular o perfil
 * `traj` o tempo de rajada em segundos 

"""
function S2(p::NBR6123Profile, z, traj=3)
    t = log10(clamp(traj, p.tlims...))
    z = clamp(z, 5.0, p.zg) #Limitar a altura. 
    return p.Fr(t) * p.b(t) * (z/10)^p.p(t)
end
velocity(p::NBR6123Profile, z, traj=3) = p.V0 * S2(p, z, traj)

(p::NBR6123Profile)(z, traj=3600) = velocity(p, z, traj)

"""
`S3(m,P;checklims=true)`

Cálcula o fator estatístico S₃ para um nível de probabilidade `P` e vida útil
da edificação `m`.

O parâmetro `checklims` determina se os limites da tabela B.1 da NBR 6123:2023 devem
ser impostos.

"""
function S3(m=50, P=0.63; checklims=true)

    if checklims
        if m < 1 || m > 200
            error("O intervalo de tempo deve estar na faixa 2 ≤ m ≤ 200 anos")
        end
        if P < 0.1 || P > 0.90
            error("A probabilidade deve estar na faixa 0.10 ≤ Pₘ ≤ 0.90")
        end
    end
    return 0.54*(-log(1-P)/m)^(-0.157)
end


