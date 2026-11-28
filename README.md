<p align="center">
  <p align="center"><i>Finite element analysis for thermal solid bodies in the building domain.</i></p>
</p>

thrmFEM is a Python 3.11+ finite element analysis package focusing on the thermal domain.

## ✨ Highlights
- ✅ 100% Python package based on [FElupe](https://felupe.readthedocs.io/en/latest/felupe.html)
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

The [documentation](https://thrmfem.readthedocs.io/en/stable/) covers more details, like
required and optional dependencies and how to install the latest development version.

## 🚀 Getting Started
This minimal code-block demonstrates a ....

```python
import numpy as np
```

## 📖 Documentation
The documentation is located [here](https://thrmfem.readthedocs.io/en/stable/).
Documentation for the actual FEM-engine is located [here](https://felupe.readthedocs.io/en/stable/)

## 📄 Changelog
All notable changes to this project will be documented in [this file](CHANGELOG.md).
The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and
this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 📚 References
((todo)))

## 🔓 License
thrmFEM - finite element analysis tools for the thermal domain (C) 2026-2027 Achim
Geissler, Muttenz (Switzerland).

This program is free software: you can redistribute it and/or modify it under the terms
of the GNU General Public License as published by the Free Software Foundation, either
version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program.
If not, see <https://www.gnu.org/licenses/>.
