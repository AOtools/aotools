import numpy as np

from aotools import turbulence

def test_ftScrn():

    scrn = turbulence.ft_phase_screen(0.2, 512, 4.2/128, 30., 0.01)

def test_ftShScrn():
    scrn = turbulence.ft_sh_phase_screen(0.2, 512, 4.2/128, 30., 0.01)


def test_ft_sh_phase_screen_integer_seed_matches_generator():
    params = (0.2, 64, 4.2 / 128, 30.0, 0.01)
    seed = 1234

    screen = turbulence.ft_sh_phase_screen(*params, seed=seed)
    from_generator = turbulence.ft_sh_phase_screen(*params, seed=np.random.default_rng(seed))
    repeated = turbulence.ft_sh_phase_screen(*params, seed=seed)

    np.testing.assert_array_equal(screen, from_generator)
    np.testing.assert_array_equal(screen, repeated)
