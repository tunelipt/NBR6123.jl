

# Vamos testar a  implementação da NBR6123:2023

# Velocidade está errada. Mais fácil comparar os coeficientes diretamente
p1 = NBR6123Profile(1.0, cat=1)

@test S2(p1, 5, 3)    ≈  1.06 atol=1e-2
@test S2(p1, 5, 30)   ≈  0.95 atol=1e-2
@test S2(p1, 5, 600)  ≈  0.79 atol=1e-2
    
@test S2(p1, 50, 3)    ≈  1.21 atol=1e-2
@test S2(p1, 50, 30)   ≈  1.14 atol=1e-2
@test S2(p1, 50, 600)  ≈  0.99 atol=1e-2

@test S2(p1, 200, 3)    ≈  1.32 atol=1e-2
@test S2(p1, 200, 30)   ≈  1.27 atol=1e-2
@test S2(p1, 200, 600)  ≈  1.13 atol=1e-2


p2 = NBR6123Profile(1.0, cat=2)

@test S2(p2, 5, 3)    ≈  0.94 atol=1e-2
@test S2(p2, 5, 30)   ≈  0.80 atol=1e-2
@test S2(p2, 5, 600)  ≈  0.62 atol=1e-2
    
@test S2(p2, 50, 3)    ≈  1.15 atol=1e-2
@test S2(p2, 50, 30)   ≈  1.05 atol=1e-2
@test S2(p2, 50, 600)  ≈  0.88 atol=1e-2

@test S2(p2, 200, 3)    ≈  1.29 atol=1e-2
@test S2(p2, 200, 30)   ≈  1.23 atol=1e-2
@test S2(p2, 200, 600)  ≈  1.08 atol=1e-2


p3 = NBR6123Profile(1.0, cat=3)

@test S2(p3, 5, 3)    ≈  0.88 atol=1e-2
@test S2(p3, 5, 30)   ≈  0.72 atol=1e-2
@test S2(p3, 5, 600)  ≈  0.52 atol=1e-2
    
@test S2(p3, 50, 3)    ≈  1.10 atol=1e-2
@test S2(p3, 50, 30)   ≈  0.99 atol=1e-2
@test S2(p3, 50, 600)  ≈  0.80 atol=1e-2

@test S2(p3, 200, 3)    ≈  1.27 atol=1e-2
@test S2(p3, 200, 30)   ≈  1.20 atol=1e-2
@test S2(p3, 200, 600)  ≈  1.03 atol=1e-2



p4 = NBR6123Profile(1.0, cat=4)

@test S2(p4, 5, 3)    ≈  0.79 atol=1e-2
@test S2(p4, 5, 30)   ≈  0.64 atol=1e-2
@test S2(p4, 5, 600)  ≈  0.42 atol=1e-2
    
@test S2(p4, 50, 3)    ≈  1.04 atol=1e-2
@test S2(p4, 50, 30)   ≈  0.92 atol=1e-2
@test S2(p4, 50, 600)  ≈  0.71 atol=1e-2

@test S2(p4, 200, 3)    ≈  1.23 atol=1e-2
@test S2(p4, 200, 30)   ≈  1.15 atol=1e-2
@test S2(p4, 200, 600)  ≈  0.97 atol=1e-2



p5 = NBR6123Profile(1.0, cat=5)

@test S2(p5, 10, 3)    ≈  0.74 atol=1e-2
@test S2(p5, 10, 30)   ≈  0.58 atol=1e-2
@test S2(p5, 10, 600)  ≈  0.34 atol=1e-2
    
@test S2(p5, 50, 3)    ≈  0.94 atol=1e-2
@test S2(p5, 50, 30)   ≈  0.81 atol=1e-2
@test S2(p5, 50, 600)  ≈  0.57 atol=1e-2

@test S2(p5, 200, 3)    ≈  1.16 atol=1e-2
@test S2(p5, 200, 30)   ≈  1.08 atol=1e-2
@test S2(p5, 200, 600)  ≈  0.87 atol=1e-2

# Let's test the interpolated stuff

z = 10.0:10.0:250.0

traj = NBR6123.nbr_traj
z0 = NBR6123.nbr_z0
cat = 1:5


pz0 = [NBR6123Profile(1.0, z0=z0) for z0 in z0]
pcat = [NBR6123Profile(1.0, cat=cat) for cat in cat]

S2z0 = [S2(p, z, t) for t in traj, z in z, p in pz0]
S2cat = [S2(p, z, t) for t in traj, z in z, p in pcat]

@test all(isapprox.(S2z0, S2cat, atol=1e-5))


# Testando S3
m = [2,10,25,50,100,200]
P = [0.10, 0.20, 0.50, 0.63, 0.75, 0.90]

S3nbr = [0.86  0.76  0.64  0.60  0.57  0.53
         1.10  0.98  0.82  0.78  0.74  0.68
         1.27  1.13  0.95  0.90  0.85  0.79
         1.42  1.26  1.06  1.00  0.95  0.88
         1.58  1.41  1.18  1.11  1.06  0.98
         1.77  1.57  1.31  1.24  1.18  1.09]

S3calc = round.([S3(m,p) for m in m, p in P], digits=2)

@test all(isapprox.(S3calc, S3nbr, atol=0.01))

    
