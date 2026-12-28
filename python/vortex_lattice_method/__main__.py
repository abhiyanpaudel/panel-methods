from .vlm import swept_wing

for N, M in [(4, 1), (12, 10)]:
    wing = swept_wing(2, N, M)
    print(f"{2*N*M:3} panels   CL = {wing.cl:.8f}   CDi = {wing.cdi:.8f}")
