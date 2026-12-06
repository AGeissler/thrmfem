<p align="center">
  <a href="https://thrmfem.readthedocs.io/en/latest/?badge=latest"><img src="https://github.com/user-attachments/assets/0baae1fd-f2d7-441b-90a5-5ec0e3505916" height="80"></a>
  <p align="center"><i>Finite element analysis in the thermal domain of the built environment.</i></p>
</p>

[![REUSE status](https://api.reuse.software/badge/github.com/AGeissler/thrmfem)](https://api.reuse.software/info/github.com/AGeissler/thrmfem) [![Documentation Status](https://readthedocs.org/projects/felupe/badge/?version=stable)](https://thrmfem.readthedocs.io/en/stable/?badge=stable)

thrmFEM is an open, Python-based finite element analysis package using [FElupe](https://felupe.readthedocs.io/en/latest/felupe.html) as FEM-engine and focusing on the thermal domain in the built environment.

## ✨ Highlights
- ✅ pure Python package based on [FElupe](https://felupe.readthedocs.io/en/latest/felupe.html)
- ✅ transient problem capable
- ✅ ...

[FElupe](https://felupe.readthedocs.io/en/latest/index.html) is a light-weight FEM
package. The code concerned with actually solving FEM problems in the thermal domain
would not be possible without the great support and specific development of
'SolidBodyThermal' by Andreas Dutzler (adtzlr), the developer of the FElupe system
[dutzler_felupe_2026].

> [!NOTE]
> The name *thrmFEM* is a combination of thermal (the focus domain) and FEM (finite
> element method) as a synonym for getting an insight in thermal domain problems.

## 📦 Installation
Install Python 3.11 or later, open a terminal and run

```shell
pip install thrmfem[all]
```

thrmFEM requires FElupe newer than 12.0.

The [documentation](https://thrmfem.readthedocs.io/en/stable/) covers more details, like required and optional dependencies and how to install the latest development version.

## 🚀 Getting Started
This minimal code-block demonstrates a ... ((tbd))

```python
import numpy as np
```

## 📖 Documentation
The documentation is located [here](https://thrmfem.readthedocs.io/en/stable/).
Documentation for the actual FEM-engine is located [here](https://felupe.readthedocs.io/en/stable/)

## 📚 References
((todo)))

## 🔓 License

The code and documentation in this repository are provided under the project's open‑source licenses (see [LICENSES](https://github.com/AGeissler/thrmfem/tree/main/LICENSES)). Any use of this software is subject to those licenses.
