def rainflow(history):
    distinct = [float(history[0])]
    for value in history[1:]:
        if value != distinct[-1]:
            distinct.append(float(value))
    if len(distinct) < 2:
        return []
    turns = [distinct[0]] + [distinct[i] for i in range(1, len(distinct)-1)
                             if (distinct[i]-distinct[i-1])*(distinct[i+1]-distinct[i]) < 0] + [distinct[-1]]
    stack, cycles = [], []
    for value in turns:
        stack.append(value)
        while len(stack) >= 3 and abs(stack[-1]-stack[-2]) >= abs(stack[-2]-stack[-3]):
            ran = abs(stack[-2]-stack[-3])
            if len(stack) == 3:
                cycles.append((.5, ran)); stack.pop(0)
            else:
                cycles.append((1., ran)); last = stack.pop(); stack.pop(); stack.pop(); stack.append(last)
    cycles.extend((.5, abs(b-a)) for a, b in zip(stack[:-1], stack[1:]))
    return [(count, ran) for count, ran in cycles if ran > 0]


def damage(history, curve, thickness):
    factor = max(1., thickness / curve['reference_thickness_mm']) ** curve['thickness_exponent']
    value = 0.
    for count, ran in rainflow(history):
        effective = ran * factor
        if effective < curve['cutoff_MPa']:
            continue
        index = next((i for i, threshold in enumerate(curve['lower_range_MPa']) if effective >= threshold), None)
        assert index is not None
        value += count * effective ** curve['slopes'][index] / 10 ** curve['log10A'][index]
    return value
