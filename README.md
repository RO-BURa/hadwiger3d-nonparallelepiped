# 3차원 Hadwiger 덮기: 평행육면체가 아니면 7개인가 — 부분 결과

작성일 2026-12-22 (KST). 계산과 문서 작성에 AI Assistant를 사용함.
상태: 부분 결과. 전체 질문은 풀지 못함. 수학자 검토는 받지 않음.

*English summary.* The question is whether every convex body in R^3 other than a
parallelepiped is covered by 7 smaller homothets (the equality case of Hadwiger's
conjecture, now that c(K) <= 8 is claimed in arXiv:2611.32334). By Wu (arXiv:2612.08811)
it remains open only for bodies with at most four pairwise antipodal points, a(K) <= 4.
We prove the answer for all 3-polytopes with at most 8 vertices (unconditionally) and at
most 11 vertices (using Wu's theorem), and for all bodies of revolution (c <= 6). We also
give an exact certificate that the short-arc length method of arXiv:2611.32334 cannot
reach 7 in the open range: a truncated cube with a(T) = 4 has every shadow boundary of
p_D-length at least 27/5. Details: `note-en.md`.

## 먼저 읽을 것

- 후보 메모에는 "2611.32334가 이 질문을 열린 문제로 남겼다"고 적혀 있었지만, 그 논문 본문에는 이 질문이 없다.
  이 질문은 Hadwiger 추측의 오래된 등호 조건(2^d개가 필요한 것은 평행육면체뿐)이다.
- 정육면체 근처의 안정성은 이미 Livshyts–Tikhomirov (DCG 2020)가 증명했다.
- 반대점 5개 이상(a(K) ≥ 5)인 볼록체는 Wu (arXiv:2612.08811, 2026-12)가 해결했다. 이 프리프린트는 읽고 받아들였을 뿐
  따로 검증하지 않았다. 아래 [조건부] 표시는 이 정리에 기댄다.

## 선행 연구 확인 (2026-12-23)

작업 뒤에 찾은 프리프린트와 겹치는 부분이 있다. 자세한 내용은 노트 0절.

- 꼭짓점 10개 이하 다면체의 c ≤ 7은 A. R. Pullagurla가 2026-12-03에 Lean 4 검증과 함께 먼저 냈다. 그래서 따름정리 1.6(a)(8개 이하)는
  새 결과가 아니고 다른 증명일 뿐이며, 1.6(b)에서 새로운 것은 Wu의 정리에 기댄 11개 경우뿐이다.
- 그림자 곡선 길이 방법의 한계도 Pullagurla(Zenodo, 2026-12-06)가 먼저 보였다(꼭짓점 10개 예와 원기둥). 명제 3.1은 a = 4이고 정확 증명서가 있다는 점만 다르다.
- 평행한 두 평면 위 볼록집합의 볼록 껍질(원기둥, 원뿔대 포함)은 Wu–Zhou(2019)가 해결했다. 회전체 일반 정리는 찾지 못했다.
- 읽지 못한 것: GitHub 저장소 LeeMarshall1113/hadwiger-equality-r3, Zenodo 기록 25128978(가져오기 횟수 제한).

## 결과

| 결과 | 상태 | 위치 |
|---|---|---|
| 꼭짓점 8개 이하(면 6개 이하) 다면체는 평행육면체가 아니면 c ≤ 7 (10개 이하는 Pullagurla가 먼저 증명) | 증명 | 노트 1절, 따름정리 1.6(a) |
| 꼭짓점 11개 이하(면 7개 이하) 다면체는 평행육면체가 아니면 c ≤ 7 | 증명 [조건부: Wu] | 노트 1절, 따름정리 1.6(b) |
| 일반 부등식 I(P) ≤ ⌊(n + α)/2⌋ (n 꼭짓점 수, α 서로 반대인 꼭짓점 최대 수) | 증명 | 정리 1.3 |
| 회전체는 항상 c ≤ 6 (원기둥에서 6) | 증명 | 정리 2.1 |
| 원기둥은 a = 4, c = 6: 남은 영역에서도 6개가 필요한 물체가 있음 | 증명 | 명제 4.1 |
| 모서리 8개를 깎은 정육면체 T: a(T) = 4, c(T) = 4, 모든 그림자 곡선의 p_D 길이 ≥ 27/5 | 정확 계산 (유리수) | 명제 3.1, `certificates/cert_truncated_cube.txt` |
| 무작위 다면체 480개: 모두 조명수 ≤ 5 | 수치 탐색 | 노트 5절 |

명제 3.1의 뜻: 2611.32334의 방법(방향 ±w 두 개 + 그림자 곡선을 p_D 길이 1 미만의 호로 나누기)을 7개로 줄이려면
길이 5 미만인 그림자 곡선이 필요한데, a = 4인 물체에서도 그런 방향이 없을 수 있다. 그래서 남은 경우에는 길이만 세는
논법이 아닌, "더 작은 평행이동 복사본에 들어가는 호"를 직접 다루는 논법이 필요하다.

## 막힌 지점 (3차 시도까지)

a(K) ≤ 4인 일반 볼록체에서 c(K) ≤ 7은 증명하지 못했다(Wu의 결과와 합치면 원래 질문 전체와 같다). 노트 7절에 시도한 길을 정리했다.

- **꼭짓점 12개에서 깨지는 정확한 지점 [증명]:** 반대점이 아닌 꼭짓점 쌍의 그래프가 홀수 크기 클리크 4개
  (3+3+3+3, 1+3+3+5, 1+1+5+5, 1+1+3+7, 1+1+1+9)로 갈리고, 다른 클리크끼리는 모두 반대점인 경우만 남는다.
  이때 조명수는 클리크별 관통수의 합과 정확히 같다. 법선 부채꼴로 보면 반대점 없는 닫힌 영역 4개로 구를 덮는
  Lusternik–Schnirelmann의 빠듯한 경우다.
- **1+1+1+9형은 실제로 나온다 [증명]:** 삼각형 위에 작은 9각형을 평행하게 올린 다면체(a = 4)가 이 구조이고 조명수는 4다.
- **나머지 4가지 형은 수치 탐색으로 실현되지 않았다 [수치].**
- **"클리크 하나는 방향 2개로 충분하다"는 거짓 [수치]:** 무작위 다면체에서 서로 반대점이 아닌 꼭짓점 8개, 12개짜리
  클리크가 방향 3개를 필요로 했다(`certificates/tau3_clique_example.json`). 그래서 12개 경우를 끝내려면 클리크 사이의
  반대점 조건을 직접 쓰는 새 보조정리가 필요하다.
- **꼭짓점 12개 (3차 시도, 닫지 못함):** 다섯 유형 모두 "어느 한 클리크 안에 공통 방향을 갖는 꼭짓점 셋이 하나라도 있으면
  7 이하"로 줄였다 [증명, 명제 8.1]. 평면에서는 서로 반대점이 아닌 꼭짓점 5개 중 셋이 항상 공통 방향을 갖는다 [증명, 보조정리 8.2].
  3차원 판(추측 8.3)은 무작위 다면체 800개에서 반례가 없었지만 증명하지 못했다 [수치]. 이 추측이 맞으면 3+3+3+3형만 남는다.
- **일반 경우:** 짧은 호 방법은 명제 3.1로 막히고, 매칭 방법은 원리상 꼭짓점 14개를 넘지 못하며, 반대점 없는 영역 4개로
  나누는 방법은 4 × 2 = 8에서 멈춘다. 무작위 회전 방법(뾰족한 몸체 논문 2507.08712)은 큰 법선뿔을 가진 점의 수를
  a(K) ≤ 4로 통제할 방법을 찾지 못했다.

## 파일

- `note-en.md`: 정의, 증명, 정확 계산의 설명, 탐색 결과, 남은 문제.
- `code/cert_truncated_cube.py`: 명제 3.1의 정확 검증기(표준 라이브러리 `fractions`만 사용). `python3 -I code/cert_truncated_cube.py`
- `certificates/cert_truncated_cube.txt`: 위 검증기의 출력.
- `code/realize_classes.py`: 12개 경우의 클리크 구조를 실현하려는 수치 탐색(노트 7.3).
- `code/tight_sets.py`: 추측 8.3의 수치 탐색.
- `certificates/tau3_clique_example.json`: 방향 3개가 필요한 클리크 예(부동소수점).
- `code/illum.py`, `code/explore.py`: 다면체의 조명수와 반대점 수를 부동소수점으로 계산하는 탐색 코드(numpy, scipy 필요).
  증명에는 쓰지 않았다.

## 참고 문헌

- D. Aiger, S. Har-Peled, G. Žužić, Hadwiger's covering conjecture in three dimensions, arXiv:2611.32334.
- S. Wu, Five antipodal points and the illumination of a three-dimensional convex body, arXiv:2612.08811.
- G. Livshyts, K. Tikhomirov, Cube is a strict local maximizer for the illumination number, Discrete Comput. Geom. 63 (2020) 209–228.
- S. Wu, K. Zhang, C. He, Homothetic covering of convex hulls of compact convex sets, Contrib. Discrete Math. 17 (2022) 31–37.
- L. Danzer, B. Grünbaum, Über zwei Probleme bezüglich konvexer Körper von P. Erdős und von V. L. Klee, Math. Z. 79 (1962) 95–99.
- F. W. Levi, Überdeckung eines Eibereiches durch Parallelverschiebung seines offenen Kerns, Arch. Math. 6 (1955) 369–370.
- K. Bezdek, M. A. Khan, The geometry of homothetic covering and illumination, arXiv:1602.06040.
- I. Ivanov, Illuminating primitive polytopes, arXiv:2607.08944.
- S. Wu, Y. Zhou, On the illumination of a class of convex bodies, Contrib. Discrete Math. 14 (2019).
- A. R. Pullagurla, Non-parallelepiped polytopes in R^3 with at most 10 vertices are illuminated by 7 directions, preprint (2026-12-03).
- A. R. Pullagurla, Notes on Hadwiger's illumination problem, Zenodo 10.5281/zenodo.24829821 (2026-12-06).
