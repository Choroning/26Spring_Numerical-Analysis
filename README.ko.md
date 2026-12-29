# [2026학년도 봄학기] 수치해석

![Last Commit](https://img.shields.io/github/last-commit/Choroning/26Spring_Numerical-Analysis)
![Languages](https://img.shields.io/github/languages/top/Choroning/26Spring_Numerical-Analysis)

이 레포지토리는 수치해석 과목의 강의 노트와 수업 결과물을 정리한 아카이브입니다.

*작성자: 박철원 (고려대학교(세종), 컴퓨터소프트웨어학과) - 2026년 기준 3학년*
<br><br>

## 📑 목차

- [레포지토리 소개](#about-this-repository)
- [강의 정보](#course-information)
- [사전 요구 사항](#prerequisites)
- [레포지토리 구조](#repository-structure)
- [라이선스](#license)

---


<br><a name="about-this-repository"></a>
## 📝 레포지토리 소개

- `Lecture-Notes/`에는 교재의 장 번호(`Ch##`)를 따른 강의 노트가 있고, 일부 장에는 실습 노트가 함께 있습니다. `Ch25`는 수업에서 다루지 않은 자동 미분을 보충한 단원입니다. `Ch26`은 수업에서 다루지 않은 경사 하강법의 변형과 quasi-Newton 방법을 보충한 단원으로, 7장의 최급 하강법에 이어집니다.
- `Coursework/`에는 주간 과제 12개의 과제 안내문과 해설, 배포된 빈 실습 노트북과 빈칸을 채운 노트북(Jupyter)이 있습니다.
- 모든 노트는 영어(`.md`)와 한국어(`.ko.md`) 파일이 짝을 이룹니다.

> **🤖 생성형 AI 도구 사용**
> 이 과목은 생성형 AI 도구 사용을 권장하며, 이 레포지토리는 코드 구현에 [Claude Code](https://claude.ai/download)와 [Gemini CLI](https://github.com/google-gemini/gemini-cli)를 사용합니다.

<br><a name="course-information"></a>
## 📚 강의 정보

- **학기:** 2026학년도 봄학기 (3월 - 6월)
- **소속:** 고려대학교(세종)

|학수번호      |강의명    |이수구분|교수자|개설학과|
|:----------:|:-------|:----:|:------:|:----------------|
|`DCSS305-00`|수치해석(영강)|전공선택|강신후 교수|컴퓨터소프트웨어학과|

### 과목 개요

과학과 공학 문제를 푸는 기본 수치 방법을 개관하는 영어 강의 전공선택 과목으로, Chapra와 Clough의 교재를 따라 각 방법을 Python으로 구현합니다. 교수자, 수업 일정, 평가, 수업 운영 규정, 진도는 [강의 정보 문서](Course-Information.ko.md)에 정리했습니다.

<br><a name="prerequisites"></a>
## ✅ 사전 요구 사항

- 선형대수학과 이산수학에 대한 이해
- Python 인터프리터 설치
- 과학 계산 라이브러리에 익숙함

- **💻 개발 환경**

| 도구 | 회사 |  운영체제  | 비고 |
|:-----|:-------:|:----:|:------|
|Python 3|Python Software Foundation|macOS|    |
|NumPy|NumFOCUS|macOS|수치 연산|
|SciPy|NumFOCUS|macOS|과학 연산|
|Matplotlib|NumFOCUS|macOS|시각화|
|JupyterLab|Project Jupyter|macOS|대화형 노트북|

<br><a name="repository-structure"></a>
## 🗂 레포지토리 구조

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

단원 목록과 교재의 부(Part) 구분은 [`Lecture-Notes` 색인](Lecture-Notes/README.ko.md)에 있습니다. 과제 목록은 [`Coursework` 색인](Coursework/README.ko.md)에 있습니다.

<br><a name="license"></a>
## 🤝 라이선스

이 레포지토리의 문서(강의 노트, 해설, 요약지)는 [CC BY-NC-SA 4.0](LICENSE), 코드는 [PolyForm Noncommercial 1.0.0](LICENSE-CODE)에 따라 배포됩니다. 강의자료와 교재에서 가져온 그림과 예제 코드, 강의가 배포한 과제 원본과 템플릿 코드는 원저작자에게 권리가 있으며 이 라이선스의 대상이 아닙니다.

---
