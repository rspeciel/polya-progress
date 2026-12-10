"""Count the low-energy width-three sectors by integer Sturm sequences."""


def strict_count(shift, x, k):
    # H restricted to s=shift+i, n=x-3+i, scaled by 3 at E=k/3.
    first = max(0, 3-x)
    before, previous = 0, 1
    last_nonzero_sign = 1
    changes = 0
    for i in range(first, 3):
        s, n = shift+i, x-3+i
        determinant = (3*(n+s+1)-k)*previous - 9*s*n*before
        if determinant:
            sign = 1 if determinant > 0 else -1
            changes += (sign != last_nonzero_sign)
            last_nonzero_sign = sign
        before, previous = previous, determinant
    return changes


def main():
    checked = 0
    minimum_slack = 10**9
    for shift in range(1, 20):
        for k in range(1, 151):
            count = sum(strict_count(shift, x, k) for x in range(1, 107))
            if count >= k:
                raise ValueError(f"shift={shift}, k={k}, count={count}")
            checked += 1
            minimum_slack = min(minimum_slack, k-count)
    print(f"checked {checked} shift/rank pairs; minimum k - strict count = {minimum_slack}")


if __name__ == "__main__":
    main()
