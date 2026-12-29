import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("results/conv.csv")
fig, ax = plt.subplots()

for p, g in df.groupby("p"):
    ax.loglog(g["ne"], g["error"], "o-", label=f"{p}=p")

fig.legend()

fig.savefig("results/conv.png")

    
