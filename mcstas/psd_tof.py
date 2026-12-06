import numpy as np

class PSD_TOF:
    """
    Class storing a 3D numpy array for
    - intensity
    - uncertainty
    - MC neutrons
    """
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
        I = np.stack(i, axis=1)
        E = np.stack(e, axis=1)
        N = np.stack(n, axis=1)

        return cls(I, E, N)

    def get_dict(self):
        return {
            "Intensity": self.I,
            "Error": self.E,
            "Ncount": self.N,
        }
