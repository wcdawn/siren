import numpy as np
import matplotlib.pyplot as plt
import sys

import plot_settings

if __name__ == "__main__":

    fname = sys.argv[1]
    extension = "png"
    dpi = 600

    dat = np.loadtxt(fname, delimiter=",", skiprows=1)

    mu = dat[:, 0]
    psi = dat[:, 1:]
    ngroup = psi.shape[1]

    plt.figure()
    for g in range(ngroup):
        plt.plot(mu, psi[:, g], label="g={:d}".format(g + 1))
    if ngroup <= 10:
        plt.legend()
    plt.xlabel("$\\mu$")
    plt.ylabel("$\\psi(\\mu)$")
    plt.title("SIREN Angular Distribution")
    plt.tight_layout()
    if "left" in fname:
        plt.savefig("angular_left." + extension, dpi=dpi)
    elif "right" in fname:
        plt.savefig("angular_right." + extension, dpi=dpi)
    else:
        plt.savefig("angular." + extension, dpi=dpi)

    plt.show()
