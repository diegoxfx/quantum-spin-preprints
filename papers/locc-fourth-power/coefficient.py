"""Independent Decimal calculation of contact loss. No third-party dependencies."""
from decimal import Decimal as D, localcontext


def loss(s, m, order):
    h = s/m
    r = (-h).exp()
    # Work backwards, using the contact coordinate before the step.
    suffix = D(1)
    records = []
    for j in range(m-1, -1, -1):
        w = h*j
        before = j == 0 or order == 'forward' or (order == 'alternate' and j % 2 == 0)
        if before:
            factor = ((1+w)/r-1)/(w+h)
            suffix *= factor
        H = (1-r)*r**(m-j-1)
        records.append((H, suffix))
        if not before:
            factor = w/((1+w+h)*r-1)
            suffix *= factor
    v = 1-(-s).exp()
    avg = sum(H*K for H, K in records)/v
    excess = avg*v-s
    V = sum(H*(K-avg)**2 for H, K in records)
    a = b = c = D(0)
    for H, K in records:
        tune = 1-excess*(K-avg)/V
        assert tune > 0
        a += H*tune
        b += H*tune*K
        c += H*tune.sqrt()
    assert abs(a-v)+abs(b-s) < D('1e-45')
    return m**4*(v-c)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so checks are enabled.')
    with localcontext() as ctx:
        ctx.prec = 60
        for s in (D('0.5'), D(1), D(2)):
            V = s.exp()-1-s*s/(1-(-s).exp())
            coeff = s**6/(72*V)
            print('s', s, 'limit', '%.10f'%coeff)
            for name in ('forward', 'reverse', 'alternate'):
                values = [loss(s, m, name) for m in (64, 256, 1024, 4096)]
                assert abs(values[-1]/coeff-1) < D('.008')
                print('%9s'%name, ' '.join('%.10f'%v for v in values))
    print('OK. Scaled coherence losses for 36 meshes.')
