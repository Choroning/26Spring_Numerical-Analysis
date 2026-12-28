# Course Information

[Repository Guide](README.md) | [English](Course-Information.md) | [한국어](Course-Information.ko.md)

> **Last Updated:** 2026-12-29

## Table of Contents

- [1. Instructor and Research Lab](#1-instructor-and-research-lab)
- [2. Schedule and Class Format](#2-schedule-and-class-format)
- [3. Assessment](#3-assessment)
- [4. Course Policies](#4-course-policies)
- [5. Weekly Plan and Progress](#5-weekly-plan-and-progress)
- [6. References](#6-references)

---

<br>

## 1. Instructor and Research Lab

- **Instructor:** Prof. Shinhoo Kang
- **Office Hours:** Tuesday 13:00 ~ 14:00

---

<br>

## 2. Schedule and Class Format

- **Course Description:** An overview of the fundamental numerical methods for solving scientific and engineering problems in fields such as data science, life science, finance, aerospace engineering, and mechanical engineering. The course covers error analysis, numerical differentiation and integration, solving linear systems and nonlinear equations, interpolation, regression, eigenvalues, optimization, and ordinary differential equations.
- **Course Type:** Major elective
- **Department:** Department of Computer Science and Software Engineering
- **Intended For:** Third-year students
- **Prerequisites:** Linear Algebra, Discrete Mathematics, Python (recommended)
- **Credits:** 3 credits (3 hours per week)
- **Class Times:** Tuesday 11:00 ~ 11:50 (in-person class)
- **Class Format:** Lectures are given in English, and each week consists of 2 hours of online lectures and 1 hour of in-person class. The online lectures are given as video lectures provided by the instructor.
- **Course Website:** LMS (announcements, lecture slides, and assignments)

---

<br>

## 3. Assessment

| Item | Weight |
|:-----|-----:|
| Final exam | 40% |
| Midterm exam | 30% |
| Assignments | 24% |
| Attendance | 6% |

- **Grading:** Assessment scores are disclosed.
- **Assignments:** There are twelve weekly homework assignments that combine programming tasks and problem-solving exercises. Explanations of the assignments are in the [`Coursework` index](Coursework/README.md).
- **Midterm Exam:** Held in person in week 8.
- **Midterm Exam Scope:** the material taught up to the exam date, from the `N00_Orientation` deck through the `N14_Ch7-Optimization-2` deck, that is, Chapters 1-13.
- **Final Exam:** Held in person in week 16.
- **Final Exam Scope:** focuses on the material taught after the midterm, from the `N15_Ch14-Regression` deck through the `N28_Ch24-BVP` deck, that is, Chapters 14-24.

---

<br>

## 4. Course Policies

- **Attendance:** Regular attendance is expected. No grade may be assigned for absences of 1/3 or more of the class days, except for unavoidable absences deemed necessary by the instructor, and even with excused absences the actual attendance must be at least 1/2 of the classes.
- **Use of Generative AI:** This course encourages the use of AI agents.
- **Plagiarism and Cheating:** Students are encouraged to discuss class topics among themselves, but each student must complete the assignments independently. Any sharing of code or plagiarism is considered academic dishonesty and results in strict disciplinary action.
- **Exam Conflicts:** Students who have a conflict with an in-class exam must notify the instructor immediately.

---

<br>

## 5. Weekly Plan and Progress

| Week | Class Dates (Tue) | Planned Topic | Lecture Decks Covered |
|:---:|:-----|:-----|:-----|
| W01 | 3/3 | Python basics (Chapters 1-3) | N00_Orientation<br>N01_Ch1 (modeling)<br>N02_Ch2 (Python fundamentals)<br>N03_Ch3 (Python programming) |
| W02 | 3/10 | Source of errors (Chapter 4) | N04_Ch4 (roundoff and truncation errors) |
| W03 | 3/17 | Linear systems of equations (Chapters 8-9) | N05_Ch8 (linear systems)<br>N06_Ch9 (Gauss elimination) |
| W04 | 3/24 | Linear systems of equations (Chapters 10-11) | N07_Ch10 (LU factorization)<br>N08_Ch11 (matrix inverse and condition number) |
| W05 | 3/31 | Eigenvalues and eigenvectors (Chapter 13) | N09_Ch12 (iterative methods for linear systems)<br>N10_Ch13 (eigenvalues) |
| W06 | 4/7 | Nonlinear equations (Chapters 5-6) | N11_Ch5 (root finding: bracketing methods)<br>N12_Ch6 (root finding: open methods) |
| W07 | 4/14 | Optimization (Chapter 7) | N13_Ch7-Optimization-1<br>N14_Ch7-Optimization-2 |
| W08 | 4/21 | Midterm exam | - |
| W09 | 4/28 | Linear and nonlinear regression (Chapters 14-15) | N15_Ch14-Regression<br>N16_Ch15-NonLinearRegression |
| W10 | 5/5 | Fourier analysis (Chapter 16) | Public holiday (5/5 Children's Day)<br>N17_Ch16-FourierSeries<br>N18_Ch16-FourierAnalysis |
| W11 | 5/12 | Data interpolation (Chapters 17-18) | N19_Ch17-Interpolation<br>N20_Ch18-Spline |
| W12 | 5/19 | Numerical integration (Chapters 19-20) | N21_Ch19-Integration-1<br>N22_Ch20-Integration-2 |
| W13 | 5/26 | Numerical differentiation (Chapter 21) | N23_Ch21-Differentiation<br>N24_Ch22-IVP |
| W14 | 6/2 | Solving differential equations (Chapters 22-23) | N25_Ch22-IVP-2<br>N26_Ch22-IVP-3 |
| W15 | 6/9 | Solving differential equations (Chapter 24) | N27_Ch23-StiffODE<br>N28_Ch24-BVP |
| W16 | 6/16 | Final exam | - |

`Ch25`-`Ch26` are supplementary units on automatic differentiation and on gradient descent variants and quasi-Newton methods, which the course did not cover, so they correspond to no week in the progress table above.

---

<br>

## 6. References

| Type | Contents |
|:-----|:-----|
| Textbook | S. C. Chapra and D. E. Clough, *Applied Numerical Methods with Python for Engineers and Scientists*. New York, NY, USA: McGraw-Hill, 2022. |
| Lecture slides | Slides provided by the instructor, based on the slides by the textbook authors (Chapra and Clough), and online video lectures |
| Lab materials | Jupyter notebook lab materials distributed by the instructor (Lab01-Lab15) |
| Supplementary-Unit Reference | Chapter 25: A. G. Baydin, B. A. Pearlmutter, A. A. Radul, and J. M. Siskind, "Automatic differentiation in machine learning: A survey," *Journal of Machine Learning Research*, vol. 18, no. 153, pp. 1-43, 2018.<br>Chapter 26: L. Bottou, F. E. Curtis, and J. Nocedal, "Optimization methods for large-scale machine learning," arXiv:1606.04838v3, 2018. |
