from random import Random


def path_sign(gates, path):
    value, phase, index = 0, 0, 0
    for gate, src, dst in gates:
        bit = (value >> src) & 1
        if gate == 'H':
            out = (path >> index) & 1
            phase ^= bit & out
            value ^= (bit ^ out) << src
            index += 1
        elif gate == 'CNOT':
            value ^= bit << dst
        elif gate == 'X':
            value ^= 1 << src
        elif gate == 'Z':
            phase ^= bit
    return phase


def pushed_markers(gates):
    markers = []
    for gate, src, dst in gates:
        if gate == 'H':
            bit = 1 << src
            exchanged = [((x ^ z) & bit) for x, z in markers]
            markers = [(x ^ delta, z ^ delta) for (x, z), delta in zip(markers, exchanged)]
            markers.append((0, bit))
        elif gate == 'CNOT':
            markers = [(x ^ (((x >> src) & 1) << dst),
                        z ^ (((z >> dst) & 1) << src)) for x, z in markers]
    return markers


def multiply(left, right, size):
    result = []
    for row in left:
        acc = 0
        for col in range(size):
            if (row >> col) & 1:
                acc ^= right[col]
        result.append(acc)
    return result


def audit(gates):
    markers = pushed_markers(gates)
    h = len(markers)
    constant = path_sign(gates, 0)
    linear = [path_sign(gates, 1 << i) ^ constant for i in range(h)]
    polar, quadratic, inverse = ([0] * h for _ in range(3))
    for i in range(h):
        quadratic[i] |= linear[i] << i
        for j in range(i + 1, h):
            mixed = path_sign(gates, (1 << i) | (1 << j)) ^ linear[i] ^ linear[j] ^ constant
            polar[i] |= mixed << j
            polar[j] |= mixed << i
            quadratic[i] |= mixed << j
            value = (markers[i][0] & markers[j][1]).bit_count() % 2
            inverse[i] |= value << j
            inverse[j] |= value << i
    assert multiply(polar, inverse, h) == [1 << i for i in range(h)]
    product = multiply(inverse, quadratic, h)
    c2 = 0
    for i in range(h):
        for j in range(i + 1, h):
            c2 ^= (((product[i] >> i) & (product[j] >> j)) ^
                   ((product[i] >> j) & (product[j] >> i))) & 1
    s = h // 2
    expected = constant ^ c2 ^ ((s * (s - 1) // 2) & 1)
    exact = sum((-1) ** path_sign(gates, path) for path in range(1 << h))
    assert exact == (-1) ** expected * (1 << s)
    return h * (h - 1) // 2


def run():
    rng = Random(102344)
    minus_identity = [('X', 0, 0), ('Z', 0, 0), ('X', 0, 0), ('Z', 0, 0)]
    sign_witness = [(gate, 0, 0) for gate in ['H', 'Z', 'H', 'Z', 'X']]
    cases = [[('H', 0, 0), ('H', 0, 0)], minus_identity, sign_witness]
    for _ in range(400):
        num_qubits = rng.randrange(1, 5)
        forward = []
        for _ in range(10):
            gate = rng.choice(['H', 'X', 'Z'] + ['CNOT'] * (num_qubits > 1))
            if gate == 'H' and sum(item[0] == 'H' for item in forward) >= 5:
                gate = 'Z'
            src = rng.randrange(num_qubits)
            choices = [i for i in range(num_qubits) if i != src]
            dst = rng.choice(choices) if gate == 'CNOT' else 0
            forward.append((gate, src, dst))
        circuit = forward + list(reversed(forward))
        if rng.randrange(2):
            circuit.extend(minus_identity)
        cases.append(circuit)
    pairs = sum(audit(gates) for gates in cases)
    print(f'{len(cases)} exact closed Gaussian circuits, {pairs} chronological marker pairs, all Arf signs verified')


if __name__ == '__main__':
    run()
