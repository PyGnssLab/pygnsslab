from pathlib import Path

import numpy as np
import pytest

DATA = Path(__file__).parent / "data"

#: ZIMM coordinates of the CODE daily SINEX solution of 2024-04-09 (IGS20)
ZIMM_REF = np.array([4331296.79737151, 567556.224398335, 4633134.15706383])


#: ZIM2 (18.8 m from ZIMM) in the same solution
ZIM2_REF = np.array([4331299.60729375, 567537.66897588, 4633133.93669787])


@pytest.fixture(scope="session")
def zim2_ref() -> np.ndarray:
    return ZIM2_REF


@pytest.fixture(scope="session")
def data() -> Path:
    return DATA


@pytest.fixture(scope="session")
def zimm_ref() -> np.ndarray:
    return ZIMM_REF
