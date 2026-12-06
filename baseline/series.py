"""Count products of pairwise coprime ideal blocks by a rounded log norm."""
from flint import fmpz_poly

def euler_coefficients(histogram, limit):
    derivative = [0] * (limit + 1)
    for weight, count in histogram.items():
        for n in range(weight, limit + 1, weight):
            derivative[n] += weight * count
    pending = [0] * (limit + 1)
    answer = [0] * (limit + 1)
    def solve(left, right):
        if right - left < 48:
            for n in range(left, right + 1):
                value = pending[n] + sum(answer[i] * derivative[n-i] for i in range(left,n))
                if n == 0:
                    answer[0] = 1
                else:
                    answer[n], remainder = divmod(value,n)
                    assert remainder == 0
            return
        middle = (left + right) // 2
        solve(left,middle)
        count = right-left+1
        piece = fmpz_poly(answer[left:middle+1]).mul_low(fmpz_poly(derivative[:count]), count)
        for n in range(middle+1,right+1):
            pending[n] += int(piece[n-left])
        solve(middle+1,right)
    solve(0,limit)
    a = fmpz_poly(answer)
    assert a.derivative().left_shift(1) == a.mul_low(fmpz_poly(derivative), limit+1)
    return answer
