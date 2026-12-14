"""Zero recovery from Gauss nodes of mu = sum a_n delta_{a_n} (valid under RH)."""
import mpmath as mp
from .hankel import gauss_nodes


def recovery_table(p, rmax, nzeros=6):
    """digits[r][n-1] = correct decimal digits of gamma_n from the (r+1)-point Gauss rule."""
    true = [mp.zetazero(n).imag for n in range(1, nzeros + 1)]
    table = []
    for r in range(rmax + 1):
        nodes = gauss_nodes(p, r)
        row = []
        for n in range(nzeros):
            if n < len(nodes) and nodes[n] > 0:
                g = 1 / mp.sqrt(nodes[n])
                err = abs(g - true[n]) / true[n]
                row.append(float(-mp.log10(err)) if err > 0 else 999.0)
            else:
                row.append(None)
        table.append(row)
    return table


def gain_per_order(table, n=0):
    """Least-squares slope: digits gained per unit increase of r for zero number n+1."""
    pts = [(r, row[n]) for r, row in enumerate(table) if row[n] is not None and row[n] > 0.5 and row[n] < 900]
    if len(pts) < 3:
        return None
    m = len(pts)
    sx = sum(x for x, _ in pts); sy = sum(y for _, y in pts)
    sxx = sum(x * x for x, _ in pts); sxy = sum(x * y for x, y in pts)
    return (m * sxy - sx * sy) / (m * sxx - sx * sx)
