import numpy as np
import os

# 求積点 GSLライブラリがあったはず Scientific libraryを使う
def set_node(n:int) -> np.ndarray:
    x_node = np.zeros(n)
    for i in range(n):
        x_node[i] = -1 + 2.0*i/(n-1)

    return x_node

def lagrange(i:int, Np:int, x:float, x_node:np.ndarray):
    ans = 1.0
    for j in range(Np):
       if i == j: continue
       ans *= (x-x_node[j])/(x_node[i] - x_node[j])

    return ans

def dlagrange(i:int, Np:int, x:float, x_node:np.ndarray):
    ans = 0.0
    for j in range(Np):
        if j == i: continue
        tmp = 1.0
        for k in range(Np):
            if k == i: continue
            if k == j: tmp *= 1 / (x_node[i] - x_node[k])
            else: tmp *= (x-x_node[k]) / (x_node[i] - x_node[k])
            
        ans += tmp            

    return ans

# ガウス求積が本当に意味あるか 格子級数 精度を切り替えたときに求積点がずれる。境界だけ低く、不連続とかのところは精度を落とした方がいいらしい。  
def gauss_legendre(p: int, Np: int, x_node:np.ndarray):
    x, w = np.polynomial.legendre.leggauss(p+1) # 2P+1 accuray (M: 2p, S: 2p-1)
    M = np.zeros((Np, Np))
    S = np.zeros((Np, Np))
    for i in range(Np):
        for j in range(Np):
            for k in range(len(x)):
                M[i][j] += w[k] * lagrange(i,Np, x[k], x_node) * lagrange(j, Np, x[k], x_node) 
                S[i][j] += w[k] * dlagrange(i, Np, x[k], x_node) * lagrange(j, Np, x[k], x_node)  

    return M, S 



if __name__ == "__main__":
    os.makedirs("basis", exist_ok=True)
    for p in range(1,9): # P = 1 ~ 8
        Np = p + 1
        x_node = set_node(Np)
        M,S = gauss_legendre(p, Np, x_node)
        M_inv = np.linalg.inv(M)

        with open(f"basis/basis_p{p}.bin", "wb") as f:
            x_node.astype(np.float64).tofile(f)
            M_inv.astype(np.float64).tofile(f)
            S.astype(np.float64).tofile(f)

        print(f"***** polynomial order = {p} ***")
        print(np.array(M))
        print(np.array(M_inv))
        print(np.array(S))

        

        
