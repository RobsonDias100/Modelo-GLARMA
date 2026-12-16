# Relatório Técnico: Explicação dos Gráficos de Ajuste GLARMA

Este relatório descreve detalhadamente cada um dos gráficos gerados pelo script [ajuste_modelos.R](file:///c:/Users/robso/OneDrive/Área de Trabalho/Modelo GLARMA/AjusteGlarmaEAMA11/ajuste_modelos.R), explicando a lógica de sua programação no R e como interpretá-los sob a ótica estatística e física.

---

## 1. Gráfico de Previsões da Série Temporal
* **Arquivo:** [glarma_previsoes.png](file:///c:/Users/robso/OneDrive/Área de Trabalho/Modelo GLARMA/AjusteGlarmaEAMA11/glarma_previsoes.png)
* **Título:** *"Dados Observados vs. Ajuste GLARMA (1 semana)"*

### Como foi gerado no R?
O script extrai as médias estimadas condicionais $\mu_t$ para o **Modelo 1** (baseline apenas com intercepto) e para o **Modelo 3** (modelo completo com sazonalidades e termo autorregressivo AR(1, 24)). 
- Para permitir uma visualização clara das flutuações horárias, o gráfico plota apenas as primeiras **168 observações** (equivalente a exatamente **1 semana** de dados).
- A série observada real de PM2,5 é desenhada em cinza claro (`col = "gray60"`), a média ajustada do Modelo 1 em linha tracejada azul (`col = "blue", lty = 2`) e a do Modelo 3 em linha sólida vermelha (`col = "red", lwd = 2.5`).

### Como explicar para a professora?
- **O Fenômeno Visual:** O gráfico mostra que o **Modelo 3 (linha vermelha)** adere de forma muito mais estreita aos picos e vales diários da série real (linha cinza) do que o **Modelo 1 (linha azul)**. 
- **O Motivo:** Como o Modelo 1 não possui termos senoidais e cossenoidais na regressão ($x_t^T\beta = \beta_0$), ele tenta explicar todas as oscilações da série usando apenas a memória de curto prazo ($z_t$). Quando ocorrem mudanças sistemáticas rápidas, o modelo baseline apresenta um atraso ou "suaviza" excessivamente os picos. O Modelo 3, com as harmônicas de 24h e 12h na média determinística, já sabe conceitualmente a que hora do dia a poluição tende a subir ou descer, exigindo menos esforço da parte estocástica.

---

## 2. Gráficos de Função de Autocorrelação (ACF) dos Resíduos
* **Arquivos:**
  - [acf_residuos_modelo_1_AR1_6.png](file:///c:/Users/robso/OneDrive/Área de Trabalho/Modelo GLARMA/AjusteGlarmaEAMA11/acf_residuos_modelo_1_AR1_6.png)
  - [acf_residuos_modelo_2_AR1_6.png](file:///c:/Users/robso/OneDrive/Área de Trabalho/Modelo GLARMA/AjusteGlarmaEAMA11/acf_residuos_modelo_2_AR1_6.png)
  - [acf_residuos_modelo_3_AR1_24.png](file:///c:/Users/robso/OneDrive/Área de Trabalho/Modelo GLARMA/AjusteGlarmaEAMA11/acf_residuos_modelo_3_AR1_24.png)

### Como foram gerados no R?
- Primeiramente, calculam-se os **Resíduos de Pearson padronizados** para cada modelo. Como a distribuição é Gama, a variância teórica de $Y_t$ é $\text{Var}(Y_t) = \mu_t^2/\nu$, logo os resíduos de Pearson são obtidos por:
  $$r_t = \frac{y_t - \mu_t}{\mu_t / \sqrt{\nu}}$$
- O R executa a função padrão `acf(pearson_model, lag.max = 48)` nos resíduos de Pearson de cada modelo. A linha tracejada azul horizontal representa o limite de significância estatística ($\approx \pm 1.96/\sqrt{n}$).

### Como explicar para a professora?
- **Conceito da ACF:** A ACF mede a correlação entre o resíduo no tempo $t$ e seu valor defasado $k$ horas atrás ($r_t$ e $r_{t-k}$). Em um ajuste ideal, os resíduos devem se comportar como um **ruído branco** (independente e identicamente distribuído), ou seja, todas as barras verticais (exceto o lag 0, que é sempre 1) devem estar dentro da banda tracejada azul de significância.
- **Comparação entre os Modelos:**
  - No **Modelo 1**, a ACF mostra barras significativas recorrentes e persistentes (principalmente em lags múltiplos de 24h), indicando que sobrou muita informação temporal diária não modelada nos resíduos.
  - No **Modelo 2** (sazonalidade com AR(1, 6)), as barras nos lags longos diminuem por conta da regressão seasonal, mas ainda há uma forte autocorrelação no lag 24.
  - No **Modelo 3** (sazonalidade com AR(1, 24)), a barra no **lag 24 é drasticamente reduzida** (e muitas outras ao redor também entram na zona de não-significância), provando que a substituição da estrutura autorregressiva estocástica para o lag 24 foi fundamental para absorver a dependência diária residual.

---

## 3. Gráficos de Função de Autocorrelação Parcial (PACF) dos Resíduos
* **Arquivos:**
  - [pacf_residuos_modelo_1_AR1_6.png](file:///c:/Users/robso/OneDrive/Área de Trabalho/Modelo GLARMA/AjusteGlarmaEAMA11/pacf_residuos_modelo_1_AR1_6.png)
  - [pacf_residuos_modelo_2_AR1_6.png](file:///c:/Users/robso/OneDrive/Área de Trabalho/Modelo GLARMA/AjusteGlarmaEAMA11/pacf_residuos_modelo_2_AR1_6.png)
  - [pacf_residuos_modelo_3_AR1_24.png](file:///c:/Users/robso/OneDrive/Área de Trabalho/Modelo GLARMA/AjusteGlarmaEAMA11/pacf_residuos_modelo_3_AR1_24.png)

### Como foram gerados no R?
- Utiliza-se a função nativa `pacf(pearson_model, lag.max = 48)` sobre os mesmos resíduos de Pearson padronizados definidos acima. 

### Como explicar para a professora?
- **Conceito da PACF:** Ao contrário da ACF (que mede a correlação total incluindo os caminhos indiretos através de lags intermediários), a PACF mede a correlação direta e pura entre $r_t$ e $r_{t-k}$, removendo o efeito dos lags $1, 2, \dots, k-1$. Ela é a ferramenta clássica para identificar a ordem de processos autorregressivos (AR).
- **Comparação entre os Modelos:**
  - A PACF do **Modelo 1** e do **Modelo 2** acusa uma forte correlação direta exatamente no lag 24 (a barra vertical no lag 24 ultrapassa muito a linha de significância), o que é um diagnóstico claro de que o operador autorregressivo precisava incluir a defasagem temporal de 24h.
  - Na PACF do **Modelo 3**, essa correlação no lag 24 foi controlada e zerada pelo operador estocástico $z_t$ configurado com lags `c(1, 24)`. Isso demonstra matematicamente a adequação da escolha dos lags na nossa equação.
