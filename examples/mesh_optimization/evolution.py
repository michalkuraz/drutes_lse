"""Seeded, generational DE/rand/1/bin for the synthetic catchment."""
import numpy as np


def mesh_spec(vector):
    outer, inner, extent, catchment = vector
    coarse = round(250 + 1000*outer)
    fine = 25 * (min(250,0.8*coarse)/25)**inner
    head = ("none","W1","E1","both")[min(3,int(4*catchment))]
    tiles = max(int(head=="none"), round(240*extent))
    return coarse, round(fine*8)/8, tiles/600, head


def evolve(evaluate, record, *, size, generations, patience, seed):
    if size < 4 or generations < 1 or patience < 1 or seed < 0:
        raise ValueError("DE requires population >= 4, generations and patience >= 1, and a nonnegative seed")
    rng = np.random.default_rng(seed)
    population = np.column_stack([(rng.permutation(size)+rng.random(size))/size for _ in range(4)])
    population[0] = [1,1,0,0]  # Establish a cheap feasible incumbent when possible.
    population[1] = [.25,np.log(2)/np.log(10),0,.9]  # 500 m lowland, 50 m in both headwaters
    population[2] = [.25,np.log(5)/np.log(10),0,.9]  # paired 125 m headwater comparison
    evaluate(population[:1],0)
    scores = list(evaluate(population,0))
    best = min(scores)
    record(0,best,0)
    stalled = 0
    for generation in range(1,generations+1):
        trial = population.copy()
        weight = rng.uniform(.5,1.)
        for i in range(size):
            others = np.delete(np.arange(size),i)
            a,b,c = rng.choice(others,3,replace=False)
            mutant = population[a]+weight*(population[b]-population[c])
            mutant = 1-np.abs(mutant%2-1)  # Reflect into the unit box.
            crossover = rng.random(4) < .8
            crossover[rng.integers(4)] = True
            trial[i,crossover] = mutant[crossover]
        offspring = evaluate(trial,generation)
        for i,score in enumerate(offspring):
            if score <= scores[i]:
                scores[i] = score
                population[i] = trial[i]
        new_best = min(scores)
        stalled = stalled+1 if new_best == best else 0
        best = new_best
        record(generation,best,stalled)
        if best[0]==0 and stalled>=patience:
            return generation,"stalled"
    return generation,"generation_budget"
