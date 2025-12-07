import numpy as np
from scipy.optimize import curve_fit


def model(L, pc, A, nu):
    return pc + A * (L**(-1./nu))


def main():
    datafile_path = "./bin/clang-release-win/all_data.dat"
    _L = []
    _P = []
    _W = []
    with open(datafile_path, 'r') as f:
        lines = f.readlines()
        #lines.remove(lines[0])
        for line in lines:
            tokens = line.split(' ')
            _L.append(float(tokens[0]))
            _P.append(float(tokens[1]))
            _W.append(float(tokens[2]))
    L = np.array(_L, dtype=float)
    P = np.array(_P, dtype=float)
    W = np.array(_W, dtype=float)

    p0 = np.array([0.592, 0.5, 1.34])

    print(L)
    print(P)
    print(W)

    params, cov = curve_fit(model, L, P, p0=p0, maxfev=10000)
    pc, A, nu = params
    pc_err, A_err, nu_err = np.sqrt(np.diag(cov))

    print("Fit results:")
    print(f"  pc   = {pc:.12f} +- {pc_err:.12f}")
    print(f"  A    = {A:.12f} +- {A_err:.12f}")
    print(f"  nu = {nu:.12f} +- {nu_err:.12f}")


if __name__ == "__main__":
    main()
