# FindMechanism은 어떻게 작동하나

[English](HOW_IT_WORKS.md)

반응물과 생성물을 넣으면 세 가지를 한다.

1. **반응 mechanism을 추천한다.** 가장 그럴듯한 것을 맨 앞에, 나머지는 추정 barrier 순서로 보여 준다.
2. 그 mechanism에 맞는 **collective variable(CV)을 추천한다.** Umbrella window와 wall도 함께 정한다.
3. 필요하면 **input file을 만든다.** Gaussian과 ORCA는 반응물, transition state, 생성물 하나하나의 계산용이고, Amber와 PLUMED는 CV를 따라가는 free energy 계산용이다.

## 단계마다 쓴 알고리즘과 데이터

| 단계 | 알고리즘 | 바탕이 된 데이터 |
|---|---|---|
| 분자 읽기 | SMILES는 RDKit, 구조 파일은 원소와 거리에서 결합과 전하를 정함 | 없음 |
| 어느 결합이 바뀌나 | 끊고 만드는 결합 수가 가장 적은 답을 찾음 (principle of minimum chemical distance). 원자 구분은 Morgan 알고리즘처럼 이웃을 따라 세분 | 없음. Reaction-QM 1,000개와 RDB7 965개로 시험 |
| 가능한 mechanism | 결합 변화의 모든 순서를 시도. 하나씩 또는 여러 개가 한꺼번에, 도움 없이 또는 물, carboxylate, carboxylic acid, imidazole이 proton을 옮기는 경우까지 | 효소에서 어떤 side chain이 proton을 옮기는지는 M-CSA로 확인 |
| 각 상태의 에너지 | 중성 분자는 graph network 셋의 평균. 그 밖에는 결합과 작용기 값의 합 (Benson의 additivity), 전하는 pKa로 | RGD1과 Reaction-QM 반응 316,371개. 값 144개는 그중 292,957개에 맞춤 |
| 각 단계의 barrier | 중성 분자는 graph network 셋의 평균. 물속 음이온은 측정된 속도 상수. 그 밖에는 Marcus 식으로 구한 뒤, 결합이 똑같이 바뀌는 알려진 반응 쪽으로 보정 | 반응 316,371개. 속도 상수 40개. 반응 335,199개, pattern 103,242개 |
| 어느 mechanism을 추천하나 | Barrier가 가장 낮은 것. 무너질 수 있는 중간체가 있거나 바뀌는 결합이 더 많으면 뒤로 보냄 | 훈련용 반응의 중간체 10,401개를 물속 GFN2-xTB로 최적화한 결과 |
| Transition state 모델 | Distance geometry, 시작 구조 24개. 바뀌는 결합은 transition state에서 흔한 길이로 둠 | 같은 반응들의 길이 중앙값 |
| Collective variable | 바뀌는 거리의 합. 끊어지는 결합은 더하고 생기는 결합은 뺌. 다섯 개 이상이면 가장 많이 변하는 네 개 | Reaction-QM 반응 경로 19,662개로 규칙을 정하고 Transition1x 경로 1,500개로 시험 |
| Input file | 매뉴얼을 따른 틀 | Gaussian, ORCA, Amber, PLUMED 매뉴얼. Gaussian keyword는 ioChem-BD에 공개된 transition state 계산과 비교 |
| 논문 추천 | 반응 종류마다 정해 둔 논문 목록 | 모든 DOI를 Crossref로 확인. 공개된 input은 PLUMED-NEST로 연결 |

## 무엇을 학습했나

학습한 것은 세 가지다. 중성 반응에는 graph network, 나머지에는 손으로 따라가며 확인할 수 있는 통계, 그리고 어떤 중간체가 버티는지다. 이온에서 학습한 것은 없고, 이온 반응의 barrier는 측정된 속도 상수에서 나온다.

**Graph network.** 반응을 그래프로 읽는다. 원자마다 반응 전후의 원소, 전하, 이웃 수, 고리 크기가, 결합마다 전후의 차수가 들어간다. 각 원자는 여섯 층에 걸쳐 이웃의 정보를 모은다.
- Reaction energy는 분자를 하나씩 따로 읽어, 생성물의 합에서 반응물의 합을 뺀 값이다. 그래서 여러 단계의 에너지를 더하면 전체 반응의 에너지가 된다.
- 모든 반응을 정방향과 역방향으로 읽어 평균한다. 정방향 barrier에서 역방향 barrier를 빼면 언제나 reaction energy다.
- 학습한 반응의 크기, 곧 수소를 뺀 원자 열 개까지만 쓴다. 더 큰 반응은 바뀌는 결합의 둘레만 읽고, 이때 고리 밖의 단일 결합만 자른다. 그래도 열 개가 넘으면 모든 숫자를 규칙으로 구한다.
- 라디칼이 아닌 중성 분자 가운데 H, C, N, O, F, Si, P, S, Cl로 된 것에 쓴다. 숫자는 `findmechanism_network.npz`(8.5 MB)에 있고 NumPy만 있으면 된다. [`network.py`](../findmechanism/data/network.py)로 원본 파일에서 다시 만들 수 있다 (PyTorch와 GPU 필요).

| 부분 | 반응 수 | 쓰임 |
|---|---:|---|
| Training | 316,371 | 신경망의 숫자를 학습 |
| Validation | 18,828 | 신경망 고르기: 크기, 학습 방법, 몇 개를 평균할지 |
| Test | 37,039 | 결과. 다 고른 뒤 한 번만 봄 |
| 그중 hard | 5,873 | 반응의 어떤 분자도 training과 validation에 없음 |
| RDB7 | 11,447 | 둘째 시험. 계산 수준이 더 높은 다른 자료. 다른 부분에도 있는 479개는 뺌 |

어느 부분에 들어가는지는 반응의 분자에서 계산한 번호로 정하므로 같은 반응은 늘 한곳에 있다. 반응을 그래프로 놓고 정방향과 역방향으로 다시 비교했을 때도 두 부분에 걸친 반응은 없었다. 더 단순한 모델 둘도 같은 부분으로 학습하고 시험했다.

| Barrier 오차의 중앙값 (kcal/mol) | Validation | Test | Hard | RDB7 |
|---|---:|---:|---:|---:|
| 규칙과 통계 (1.2.0) | 7.5 | 8.4 | 10.3 | 8.6 |
| 결합과 결합 변화에 대한 선형 모델 | 8.3 | 8.3 | 9.8 | 12.2 |
| 같은 입력을 쓰는 작은 신경망 | 5.6 | 5.7 | 7.1 | 12.0 |
| **Graph network (1.3.0)** | **2.9** | **2.9** | **3.6** | **4.9** |

| Reaction energy 오차의 중앙값 (kcal/mol) | Validation | Test | Hard | RDB7 |
|---|---:|---:|---:|---:|
| 규칙과 통계 (1.2.0) | 5.7 | 5.9 | 6.5 | 6.8 |
| 결합과 결합 변화에 대한 선형 모델 | 2.4 | 2.4 | 3.6 | 4.8 |
| 같은 입력을 쓰는 작은 신경망 | 2.8 | 2.9 | 4.3 | 5.6 |
| **Graph network (1.3.0)** | **1.1** | **1.1** | **1.8** | **3.1** |

Barrier의 평균 오차는 더 커서 test 4.9, RDB7 6.9다. 각각 3 %와 6 %는 20 kcal/mol 넘게 틀린다. 1.2.0의 규칙은 test 반응의 5 %, RDB7의 10 %에 값을 내지 못했고, 이 반응들은 그 줄에서 빠져 있다.

**큰 분자는 나아지지 않았다.** BH9의 반응 143개는 원자 수의 중앙값이 39개, 학습한 반응은 17개다. 여기서 평균 오차는 barrier 9.5 kcal/mol (전에는 9.3), energy 11.5 (11.5)다. 원자 열 개 한계가 없으면 barrier 오차가 15.6으로 규칙보다 나빴다. 이 한계는 학습한 반응의 크기에서 나온 값이지만, BH9 결과를 본 뒤에 정했다.

**물속 음이온.** 이온은 반응하기 전에 둘러싼 물을 먼저 떼어 내야 해서, 기체상 중성 분자에서 배운 것이 맞지 않는다. 그래서 25 °C에서 측정된 속도 상수에서 시작한다. Methyl halide, epoxide, ester, amide, carbamate, phosphate와 hydroxide의 반응([Mabey and Mill 1978](https://doi.org/10.1063/1.555572)), 2,4-dinitrofluorobenzene과 hydroxide의 반응([Anal. Sci. 1998, 14, 121](https://doi.org/10.2116/analsci.14.121)), 다른 이온은 Swain–Scott 상수다. 여기에 leaving group, 가지, 이웃 작용기의 효과를 더한다. 

| 측정된 barrier | 반응 수 | 평균 오차, 1.2.0 | 평균 오차, 1.3.0 | 최대 |
|---|---:|---:|---:|---:|
| 규칙을 만들 때 본 값 | 39 | | 0.2 kcal/mol | 0.8 |
| 첫 시험. 예측하기 전에 목록을 정함 | 43 | 5.0 kcal/mol | 2.1 kcal/mol | 22.6 |
| 둘째 시험. 고치기 전에 목록을 정함 | 13 | 5.8 kcal/mol | 0.9 kcal/mol | 2.7 |

첫 시험에서 큰 오류가 나왔다. Hydroxide가 allyl기의 먼 쪽 탄소를 공격하는 반응에 barrier가 거의 없었다. 이것과 작은 오류들을 고쳤으므로 43개(지금은 0.8)는 더 이상 시험이 아니고, 고친 규칙의 시험은 둘째 목록이다. N–H가 있는 phenol carbamate는 isocyanate를 거쳐 반응해서 아직 6 kcal/mol쯤 틀린다. 측정값이 하나뿐인 방향족 고리는 대략의 값이다. 1,4-Cyclohexadiene에서 H2가 나오는 반응도 측정값 43 kcal/mol을 쓴다. 학습 자료에 이런 반응이 없기 때문이다. 모든 값은 [`checks/measured.tsv`](../checks/measured.tsv)에 있다.

아래는 통계로 학습한 부분이다.

**Pattern.** 반응마다 결합이 바뀌는 모양을 네 단계로 적는다. Claisen rearrangement는 이렇게 된다.

| 단계 | Pattern | 담긴 것 |
|---|---|---|
| 이웃까지 본 고리나 사슬 | `C3+C3vC3^C4xO2^C3v` | 원소, 이웃 원자 수, + 생김, x 끊어짐, ^ 강해짐, v 약해짐 |
| 고리나 사슬 | `C+CvC^CxO^Cv` | 이웃 원자 수를 뺀 것 |
| 바뀌는 결합의 모양과 원소 | `+v^x^v: C-O > C-C` | |
| 바뀌는 결합만 | `C-O > C-C` | |

반응이 세 개 이상인 pattern마다 반응 수, barrier의 분포, reaction energy에 대한 barrier의 직선, transition state에서 각 결합 길이의 중앙값을 저장한다.

**결합 에너지.** 결합과 작용기 144개의 값은 교과서 값에서 시작해, 계산된 reaction energy에 robust regression으로 맞췄다 (iteratively reweighted least squares 15회, 반응마다 가중치 1/max(오차, 4 kcal/mol), 데이터가 충분하지 않으면 교과서 값에 머물게 하는 항 포함).

**중간체.** 중간체가 실제로 있을 수 없다면 추정 barrier가 낮아도 틀린 mechanism이다. 그래서 훈련용 반응 3,705개에서 프로그램이 제안한 중간체 10,401개를 GFN2-xTB ([Bannwarth 등 2019](https://doi.org/10.1021/acs.jctc.8b01176))로 물속([ALPB](https://doi.org/10.1021/acs.jctc.1c00471))에서 최적화했다. 결합을 유지한 것은 28 %였다. 이 결과로 logistic regression을 학습해, 전하나 홀전자가 있는 원자, 결합 수가 특이한 원자, 반대 전하 사이의 거리를 보고 중간체가 버틸 확률을 구한다. 순서를 정할 때 틀림없이 무너지는 중간체는 30 kcal/mol로, 버티는 중간체는 0으로 치고, 최소보다 더 바뀌는 결합은 하나에 16으로 친다. 두 숫자는 훈련용 반응으로 정했다. 신경망은 기체상에서 학습했고, 기체상에서는 한 단계로 가는 길이 물속보다 쉽다. 그래서 순서를 정할 때는 C=O나 benzene 고리에서 한 단계로 치환되는 길에 5를 더하고, 교과서에 나오는 중성 tetrahedral intermediate는 버티는 것으로 본다. 화면에 나오는 barrier에는 들어 있지 않다. 훈련용 반응이 모두 중성이라, 이온에서 시작하는 반응에는 쓰지 않는다.

**시험.** 열 개 중 하나, 모두 37,039개 반응은 분자에서 계산한 번호로 미리 떼어 두고 학습에 쓰지 않았다. README의 거리 오차는 이 반응들로 잰 값이다.

## 반응 하나를 처음부터 끝까지

Allyl vinyl ether가 4-pentenal로 바뀌는 반응, `C=COCC=C>>C=CCCC=O`. 모든 숫자를 직접 검산할 수 있다.

1. **결합.** O3–C4가 끊어지고 C1–C6이 생긴다.
2. **규칙으로 구한 reaction energy.** 생기는 것: C–C 2개 (하나에 −90.6), C=O 1개 (−181.9), C=O에 붙은 수소 1개 (+3.7). 없어지는 것: C–O 2개 (하나에 −91.8), C=C 1개 (−161.9), C=C에 붙은 산소 1개 (+0.8). 더하고 빼면 **−14.7 kcal/mol**.
3. **규칙.** 전자 여섯 개가 고리를 따라 움직이는 반응은 에너지 변화가 없을 때의 barrier를 38 kcal/mol로 둔다. Marcus 식으로 38 × (1 − 14.7/(4 × 38))² = **31.0**.
4. **알려진 반응.** 가장 가까운 pattern `+v^x^v: C-O > C-C`에 반응이 5개 있다. 이들의 직선은 −14.7 kcal/mol에서 **21.7**을 준다.
5. **둘을 합침.** (5 × 21.7 + 1 × 31.0)/6 = **23.2**. 규칙으로 구한 값이고 1.2.0이 보여 준 값이다. 신경망을 쓸 수 없는 곳에서는 지금도 이 값을 쓴다.
6. **신경망.** 모든 원자가 중성이고 수소를 뺀 원자가 열 개보다 적으므로 신경망의 값을 쓴다. Barrier **28.0**, energy −18.4 kcal/mol, 예상 오차 2.6이다. 창에는 28로 나온다. 다른 두 mechanism은 45와 65라서 이것을 추천한다. 물속 ωB97X-D 계산은 29.1이었다 (free energy, [README](../README.md#test-runs)).
7. **Transition state.** 같은 반응 5개에서 끊어지는 C–O는 2.02 Å, 생기는 C–C는 2.36 Å이다 (중앙값). 이 길이로 모델을 만든다.
8. **CV.** ξ = d(O3–C4) − d(C1–C6). 반응물 −1.82 Å, transition state 약 −0.34 Å, 생성물 1.58 Å, window 39개.

`findmechanism "C=COCC=C>>C=CCCC=O"`로 같은 결과가 나온다. 창에서 "Show them"을 누르면 그 반응 5개와 원래 데이터에서의 번호가 나온다.

## 상태 하나하나를 위한 input

| 하는 일 | Gaussian | ORCA |
|---|---|---|
| 반응물과 생성물 최적화, 진동수 | `1_reactant`, `1_product` | `1_reactant`, `1_product` |
| Transition state 찾아가기 | `2_scan`, `3_ts_relax` | `2_neb_ts` |
| Transition state와 진동수 | `4_ts` | `2_neb_ts` |
| 양쪽 끝으로 이어지는지 확인 | `5_irc_forward`, `5_irc_reverse` | `3_irc` |
| 세 상태의 single point energy (더 정확한 수준) | `6_energy_*` | `4_energy_*` |
| 출력에서 barrier와 reaction energy 읽기 | `python3 barrier.py` | `python3 barrier.py` |

`barrier.py`는 single point energy에 진동수 계산의 열 보정을 더하고, transition state의 imaginary frequency가 정확히 하나가 아니면 알려 준다. 이 input들은 매뉴얼을 따라 만들었고, Gaussian과 ORCA로 직접 돌려 보지는 않았다. 예제 하나는 Gaussian input의 단계를 PySCF로 따라가 확인했다([README](../README.md#test-runs)의 Test runs). `barrier.py`는 두 프로그램의 공개된 출력 파일로 시험했다.

## 추천하는 논문은 어디서 오나

논문과 데이터는 하는 일이 다르다. 숫자(barrier, 결합 길이, 에너지)는 교과서 값에서 출발해 계산된 반응 데이터 두 벌에서 배웠다. 논문은 읽을거리로 보여 줄 뿐이고, 논문에서 배운 숫자는 없다.

- **출처.** 프로그램 안에 있는 논문 45편의 고정 목록이다([`__init__.py`](../findmechanism/__init__.py)의 `PAPERS`). 반응 종류에 관한 것이 26편, 계산 방법에 관한 것이 19편이다. 반응 단계의 종류에 따라 이 목록에서 고른다. 없는 논문을 지어내지 않으며, 맞는 논문이 없으면 없다고 알려 준다.
- **진짜 논문인가?** 저자, 제목, 저널, 연도, 권, 쪽을 Crossref(출판사가 논문을 등록하는 곳)의 DOI 기록과 하나씩 비교했다. 그 기록은 [`findmechanism_papers.json`](../findmechanism/findmechanism_papers.json)에 있다. 목록이 기록과 다르면 단위 시험이 실패한다.
- **철회되었나?** Crossref와 OpenAlex에 철회로 표시된 논문은 없다(2026년 12월 29일).
- **반응에 맞는 논문인가?** 논문 옆의 설명은 초록을 구할 수 있으면 초록과 비교했다(14편, 그중 한 편은 공개된 input과도). 나머지 12편은 제목과만 비교했다(같은 파일의 `note_from`).
- **직접 확인하기:** `findmechanism --check-papers`를 치면 전부 Crossref에 다시 물어본다. 1분쯤 걸리고, DOI만 보낸다.

## 살펴본 데이터

| 데이터 | 쓰임 |
|---|---|
| RGD1, Reaction-QM | 학습, 그리고 떼어 둔 부분으로 시험 |
| Transition1x, RDB7, QMrxn20, BH9 | 시험에만 |
| ioChem-BD, PLUMED-NEST, M-CSA, RxnSolvKSE, GROMACS–CP2K QM/MM dataset, 매뉴얼 | 비교, keyword, 링크 |
| Grambow와 동료들 | Transition1x, RDB7과 같은 반응이라 그 둘로 시험 |
| OMol25 | 쓰지 않음. 계정이 있어야 열리고, 반응이 아니라 구조 하나하나의 에너지 |
| SPICE, tmQM, FreeSolv, CombiSolv, SolProp, EMLE, BioExcel benchmark | 쓰지 않음. 반응이 없음 |
| OC20NEB | 쓰지 않음. 금속 표면 반응 |
| Open Reaction Database, ReactZyme, BioLiP2 | 쓰지 않음. Mechanism이나 barrier가 없음 |
| mech-USPTO-31k | 아직 쓰지 않음. 생성물 쪽에 떨어져 나간 분자가 빠져 있음 |
| PMechDB | 쓰지 않음. 페이지에 licence가 없음 |
| RDB7-Rad | 쓰지 않음. Radical 반응 |
| GMTKN55 | 쓰지 않음. 같은 질문에 RDB7이 더 많은 반응으로 답함 |

제공자, version, licence, 주소는 [`findmechanism_sources.json`](../findmechanism/findmechanism_sources.json)과 창의 "Data" 쪽에 있다. `findmechanism --check`는 반응 목록에서 학습된 숫자를 모두 다시 만들어 마지막 자리까지 비교한다.
