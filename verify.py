def verify_imo(bound):
    direct = {(small, large) for large in range(1, bound + 1)
              for small in range(1, large + 1)
              if (small**2 + large**2) % (small * large + 1) == 0}
    generated = {(1, 1)}
    for root in range(2, bound + 1):
        prev, curr = root, root**3
        while curr <= bound:
            generated.add((prev, curr))
            prev, curr = curr, root**2 * curr - prev
    if direct != generated:
        raise ValueError(direct ^ generated)
    print('IMO: matching unordered solutions:', len(direct))


def verify_collatz():
    times = []
    for exponent in range(2, 1025):
        start = value = 2**exponent - 1
        for steps in range(1, 100001):
            value = (3 * value + 1) // 2 if value % 2 else value // 2
            if value < start:
                times.append((steps, exponent))
                break
        else:
            raise ValueError(('undecided', exponent))
    maximum = max(times)[0]
    winners = [pair for pair in times if pair[0] == maximum]
    if winners != [(4161, 997)]:
        raise ValueError(winners)
    print('Collatz:', len(times), 'first descents; maximum:', winners)


if __name__ == '__main__':
    verify_imo(300)
    verify_collatz()
