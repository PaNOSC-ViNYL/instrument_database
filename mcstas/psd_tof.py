import numpy as np

class PSD_TOF:
    I = None
    E = None
    N = None

    def __init__(
        self,
        I: np.ndarray,
        E: np.ndarray,
        N: np.ndarray,
    ):
        self.I = I
        self.E = E
        self.N = N

    @classmethod
    def from_detectors(cls, detectors):
        i = []
        e = []
        n = []
        for d in detectors:
            if d.name == "detector":
                i.append(np.swapaxes(d.Intensity, 0, 1))
                e.append(np.swapaxes(d.Error, 0, 1))
                n.append(np.swapaxes(d.Ncount, 0, 1))
        I = np.stack(i)
        E = np.stack(e)
        N = np.stack(n)

        return cls(I, E, N)

    def get_dict(self):
        return {
            "Intensity": self.I,
            "Error": self.E,
            "Ncount": self.N,
        }
