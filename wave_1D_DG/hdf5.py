import argparse
import os
import h5py
import matplotlib
import matplotlib.pyplot as plt
matplotlib.use("Agg")
import numpy as np

COLOR_NUM = "#257de0"
COLOR_ANA = "#f47230"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-f",default="wave.h5") 
    ap.add_argument("-o", "--outdir", default="frames")
    ap.add_argument("--interval", type=int, default=1)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    with h5py.File(args.f, "r") as f:
        x = f["x"]["x"][...]
        params = dict(f["params"].attrs) if "params" in f else {}
        p = int(params.get("p", x.shape[1] - 1))
        ne = int(params.get("ne", x.shape[0]))

        steps = sorted((k for k in f if k.startswith("step_")), 
                        key=lambda k: int(k.split("_")[1]))[::args.interval]

        umax = 1
        ylim = 1.1*umax 

        fig, ax = plt.subplots(figsize=(8,4))
        line,  = ax.plot([], [], color=COLOR_NUM, lw=2, label="numerical (DG)")
        line_analytical, = ax.plot([], [], color=COLOR_ANA, lw=2, ls="--", label="analytical")
        ax.set_xlim(x.min(), x.max())
        ax.set_ylim(-ylim, ylim)
        ax.set_xlabel("x [m]")
        ax.set_ylabel("u")
        ax.grid(True, color="#e6e6e6", lw=0.8)
        ax.legend(loc="upper right", frameon=False)
        title = ax.set_title("t = 0", loc="left", fontsize=11)

        fig.tight_layout()
        xb = np.hstack([x, np.full((ne, 1), np.nan)]).ravel()
        for n, name in enumerate(steps):
            g = f[name]
            t = float(g.attrs["t"])
            u = np.hstack([g["u"][...], np.full((ne, 1), np.nan)])
            u_analytical = np.hstack([g["u_analytical"][...], np.full((ne, 1), np.nan)])

    
            line_analytical.set_data(xb, u_analytical)
            line.set_data(xb, u)
            title.set_text(f"t = {t:.6f} s (P = {p}, Ne = {ne})")

            fig.savefig(os.path.join(args.outdir, f"frame_{n:05d}.png"))
            
        plt.close(fig)


if __name__ == "__main__":
    main()

            


            