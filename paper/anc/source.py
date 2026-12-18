"""Report the SHA-256 digests of the five public sections used for the conditional result."""
from hashlib import sha256
from urllib.request import urlopen

base="https://raw.githubusercontent.com/openai/math/main/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026/build/"
for name in ("model","radial","renormalization","critical","correlations"):
    with urlopen(base+"sections/"+name+".tex", timeout=30) as response:
        data=response.read()
    print(name,len(data.splitlines()),"lines",sha256(data).hexdigest())
