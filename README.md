# 📊 Modelagem e Previsão de Material Particulado com Modelos GLARMA-Gama

![R](https://img.shields.io/badge/R-276DC3?style=for-the-badge&logo=r&logoColor=white)
![Python](https://img.shields.io/badge/Python-3670A0?style=for-the-badge&logo=python&logoColor=ffdd54)
![Time Series](https://img.shields.io/badge/Séries_Temporais-GLARMA--Gama-2980b9?style=for-the-badge)
![UNIFEI](https://img.shields.io/badge/UNIFEI-Iniciação_Científica-1f618d?style=for-the-badge)

Projeto de **Iniciação Científica** desenvolvido na **Universidade Federal de Itajubá (UNIFEI) – Campus Itabira**, focado em coleta, tratamento, análise exploratória e modelagem preditiva de séries temporais ambientais para **qualidade do ar (PM10 e PM2,5)** no município de **Itabira/MG**.

---

## 🎯 Objetivo

Avaliar e prever concentrações de material particulado (**PM10** e **PM2,5**) registradas por estações de monitoramento de Itabira/MG (EAMA11, EAMA21, EAMA31 e EAMA41), aplicando **Modelos GLARMA (Generalized Linear Autoregressive Moving Average)** com distribuição **Gama** e comparando diferentes estratégias de imputação de dados faltantes.

---

## ⚙️ Etapas e Metodologia

1. **Organização e Limpeza de Dados (`Organização dos Dados de Estudo/`):**
   - Consolidação de séries históricas de monitoramento de qualidade do ar (PM10 e PM2,5) em planilhas estruturadas (`.xls` / `.xlsx`).
   - Filtragem de inconsistências, tratamento de dados ausentes e preparação das bases finais.
2. **Imputação de Dados Faltantes:**
   - Comparação prática entre técnicas de imputação: **KNN**, **MICE** e **SARIMAX**.
3. **Modelagem Estatística e Diagnóstico (`AjusteGlarmaEAMA11/`):**
   - Ajuste de modelos **GLARMA-Gama** em diferentes granularidades (horária, diária, semanal e quantílica).
   - Validação de resíduos por meio de **ACF (Função de Autocorrelação)** e **Teste de Ljung-Box**.
   - Avaliação de desempenho preditivo com métricas quantitativas de erro e geração automatizada de gráficos e relatórios em LaTeX.

---

## 📈 Exemplos de Resultados Visuais

### Previsões do Modelo GLARMA
![Previsões GLARMA](AjusteGlarmaEAMA11/AjusteGlarmaEAMA11(novo)/glarma_previsoes.png)

### Diagnóstico de Autocorrelação dos Resíduos (ACF)
![ACF dos Resíduos](AjusteGlarmaEAMA11/AjusteGlarmaEAMA11(novo)/acf_residuos.png)

---

## 📁 Estrutura do Repositório

```text
Modelo-GLARMA/
├── AjusteGlarmaEAMA11/
│   ├── PM10/                        # Scripts R de ajuste, Ljung-Box e imputação para PM10
│   ├── PM25/                        # Scripts R/Python de ajuste, verossimilhança e extração MICE para PM2.5
│   ├── AjusteGlarmaEAMA11(novo)/    # Gráficos gerados (.png) e relatório técnico em LaTeX
│   ├── executar_previsoes_metricas.R
│   ├── gerar_graficos_150h.R
│   ├── find_best_window.R
│   └── artigo_glarma_completo_expandido.tex
├── Organização dos Dados de Estudo/
│   ├── PM10/                        # Bases brutas, filtradas e tratadas (EAMA11 a EAMA41)
│   └── PM2,5/                       # Bases brutas, filtradas e tratadas (EAMA11 a EAMA41)
└── *.pdf                            # Atividades e estudos introdutórios da Iniciação Científica
```

---

## 🛠 Tecnologias Utilizadas

- **R / RStudio:** modelagem GLARMA, séries temporais, testes de Ljung-Box, imputação e visualização gráfica.
- **Python:** scripts auxiliares de extração e tratamento de dados (`extract_mice_data.py`).
- **Excel:** organização, filtragem e consolidação inicial das bases das estações de monitoramento.
- **LaTeX:** documentação científica e estruturação de relatórios/artigos.

---

## 👤 Autor

**Robson Dias Carvalho Soares**  
Estudante de Engenharia de Computação — UNIFEI (Campus Itabira)  
[![LinkedIn](https://img.shields.io/badge/LinkedIn-0077B5?style=flat-square&logo=linkedin&logoColor=white)](https://www.linkedin.com/in/robson-carvalho-72ba45270/)
[![GitHub](https://img.shields.io/badge/GitHub-181717?style=flat-square&logo=github&logoColor=white)](https://github.com/RobsonDias100)
