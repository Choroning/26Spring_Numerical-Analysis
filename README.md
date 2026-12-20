# [Spring 2026] Numerical Analysis

![Last Commit](https://img.shields.io/github/last-commit/Choroning/26Spring_Numerical-Analysis)
![Languages](https://img.shields.io/github/languages/top/Choroning/26Spring_Numerical-Analysis)

This repository archives lecture notes and coursework for the Numerical Analysis course.

*Author: Cheolwon Park (Korea University Sejong, CSE) - Year 3 (Junior) as of 2026*
<br><br>

## 📑 Table of Contents

- [About This Repository](#about-this-repository)
- [Course Information](#course-information)
- [Prerequisites](#prerequisites)
- [Repository Structure](#repository-structure)
- [License](#license)

---


<br><a name="about-this-repository"></a>
## 📝 About This Repository

- `Lecture-Notes/` holds lecture notes that follow the textbook's chapter numbers (`Ch##`), and some chapters also hold lab notes. `Ch25` is a supplementary unit on automatic differentiation, which the course did not cover. `Ch26` is a supplementary unit on gradient descent variants and quasi-Newton methods, which the course did not cover; it continues the steepest descent method of Chapter 7.
- `Coursework/` holds the handouts and explanations of the 12 weekly assignments, along with the distributed blank lab notebooks and the completed notebooks (Jupyter).
- Every note comes as an English (`.md`) and Korean (`.ko.md`) pair.

> **🤖 Use of Generative AI Tools**
> This course encourages the use of generative AI tools; this repository uses [Claude Code](https://claude.ai/download) and [Gemini CLI](https://github.com/google-gemini/gemini-cli) for code implementation.

<br><a name="course-information"></a>
## 📚 Course Information

- **Semester:** Spring 2026 (March - June)
- **Affiliation:** Korea University Sejong

| Course&nbsp;Code| Course            | Type          | Instructor      | Department                              |
|:----------:|:------------------|:-------------:|:---------------:|:----------------------------------------|
|`DCSS305-00`|NUMERICAL ANALYSIS (English)|Major Elective|Prof. Shinhoo&nbsp;Kang|Department of Computer Science and Software Engineering|

### Course Overview

A major elective course taught in English that surveys the basic numerical methods for solving science and engineering problems and implements each method in Python following Chapra and Clough's textbook. The instructor, schedule, assessment, course policies, and progress are in the [course information document](Course-Information.md).

<br><a name="prerequisites"></a>
## ✅ Prerequisites

- Understanding of Linear Algebra and Discrete Mathematics
- Python interpreter installed
- Familiarity with scientific computing libraries

- **💻 Development Environment**

| Tool | Company |  OS  | Notes |
|:-----|:-------:|:----:|:------|
|Python 3|Python Software Foundation|macOS|    |
|NumPy|NumFOCUS|macOS|Numerical computing|
|SciPy|NumFOCUS|macOS|Scientific computing|
|Matplotlib|NumFOCUS|macOS|Visualization|
|JupyterLab|Project Jupyter|macOS|Interactive notebooks|

<br><a name="repository-structure"></a>
## 🗂 Repository Structure

```plaintext
26Spring_Numerical-Analysis
├── Lecture-Notes               Lecture notes and lab notes by textbook chapter
├── Coursework                  Weekly homework handouts, explanations, and notebooks
├── images                      Figures for all documents
├── Course-Information.ko.md    Course operations
├── Course-Information.md
├── LICENSE                     Documentation license (CC BY-NC-SA 4.0)
├── LICENSE-CODE                Code license (PolyForm Noncommercial 1.0.0)
├── README.ko.md
└── README.md
```

The units and the part grouping of the textbook are listed in the [`Lecture-Notes` index](Lecture-Notes/README.md). The homework is listed in the [`Coursework` index](Coursework/README.md).

<br><a name="license"></a>
## 🤝 License

The documents in this repository (lecture notes, explanations, and summary sheets) are licensed under [CC BY-NC-SA 4.0](LICENSE), and the code under [PolyForm Noncommercial 1.0.0](LICENSE-CODE). Figures and example code taken from lecture slides and textbooks, as well as assignment handouts and template code distributed by the course, belong to their original authors and are not covered by these licenses.

---
