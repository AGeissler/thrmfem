<p align="center">
  <a href="https://thrmfem.readthedocs.io/en/latest/?badge=latest"><img src="https://github.com/user-attachments/assets/cd86b3fb-db8e-40ed-b8c5-f879f032a57c" height="80"></a>
  <p align="center"><i>Finite element analysis for thermal solid bodies in the building domain.</i></p>
</p>

thrmFEM is a Python 3.10+ finite element analysis package focusing on the thermal domain.

<p align="center">
  <a href="https://felupe.readthedocs.io/en/stable/examples/"><img width="600" height="245" alt="Image" src="https://github.com/user-attachments/assets/85b38926-8cd6-45e4-8d6c-f0c8de991c2b" /></a>
</p>

## ✨ Highlights
- ✅ 100% Python package based on [FElupe](https://felupe.readthedocs.io/en/latest/felupe.html)
- ✅ ...

The underlying FEM-Tool FElupe: efficient [NumPy](https://numpy.org/)-based math is realized by element-wise operating *trailing axes* [[1]](https://doi.org/10.21105/joss.02369). The finite element method, as used in FElupe, is based on [[2]](https://doi.org/10.1017/cbo9780511755446), [[3]]() and [[4]](https://doi.org/10.1016/c2009-0-24909-9). Related scientific articles are listed in the sections of the [API reference](https://felupe.readthedocs.io/en/latest/felupe.html).

> [!NOTE]
> The name *thrmFEM* is a combination of thermal (the focus domain) and FEM (finite element method) as a synonym for getting an insight in thermal domain problems.

## 📦 Installation
Install Python, open a terminal and run

```shell
pip install thrmfem[all]
```

The [documentation](https://thrmfem.readthedocs.io/en/stable/) covers more details, like required and optional dependencies and how to install the latest development version.

## 🚀 Getting Started
This minimal code-block demonstrates a ....

```python
import numpy as np
```

<p align="center">
  <img src="https://github.com/user-attachments/assets/9f6e1267-b624-44ae-a79c-0b337369591a" alt="Solid Body" height="200px">
</p>

## 📖 Documentation
The documentation is located [here](https://thrmfem.readthedocs.io/en/stable/). Documentation for the actual FEM-engine is located [here](https://felupe.readthedocs.io/en/stable/)

## 🧩 Extension Packages
The capabilities of thrmFEM may be enhanced with extension packages created by the community.

|                    **Package**                          |                     **Description**                        |
|:-------------------------------------------------------:|:----------------------------------------------------------:|
|    [feplot](https://github.com/ZAARAOUI999/feplot)      |              A visualization tool for FElupe               |

## 🛠️ Testing

To run the thrmFEM unit tests, check out this repository and type

```
tox
```

## 📝 Scientific Publications
A list of articles in which [![thrmFEM](https://img.shields.io/badge/%F0%9F%94%8D-FElupe-white)](https://thrmfem.readthedocs.io/en/stable) is involved. If you use thrmFEM in your work, ... and optionally add your publication to this list.

<details><summary>Expand the list...</summary>

</details>

## 📄 Changelog
All notable changes to this project will be documented in [this file](CHANGELOG.md). The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 📚 References
((todo)))

## 🔓 License
thrmFEM - finite element analysis tools for the thermal domain (C) 2026-2027 Achim Geissler, Muttenz (Switzerland).

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.
