library(corrplot)
library(psych)
library(VIM)
library(ROSE)
library(caret)
library(e1071)
library(pROC)
library(DALEX)
library(gridExtra)
library(rpart)
library(vip)
library(rattle)
library(randomForest)

#Wczytanie danych
dane_diabetes = read.csv("diabetes.csv", dec = ".")
summary(dane_diabetes)
head(dane_diabetes)


#=====================
#EDA
#=====================

dane_diabetes$Outcome = as.factor(dane_diabetes$Outcome)
summary(dane_diabetes)

#statystyki opisowe
statystyki_opisowe = describe(dane_diabetes[,-9])
statystyki_opisowe


#wykresy gęstości
par(mfrow = c(3, 3), mar = c(3, 3, 2, 1))

for (i in seq_along(dane_diabetes[,-9])) {
  plot(
    density(dane_diabetes[,-9][[i]], na.rm = TRUE),
    main = names(dane_diabetes[,-9])[i],
    xlab = ""
  )
}


#wykresy pudełkowe
par(mfrow = c(3, 3), mar = c(4, 2, 2, 1))

for (i in seq_along(dane_diabetes[,-9])) {
  boxplot(
    dane_diabetes[,-9][[i]],
    main = names(dane_diabetes[,-9])[i],
    horizontal = TRUE
  )
}

#poziom zbalansowania zbioru
prop.table(table(dane_diabetes$Outcome))


#korelacja między zmiennymi
korelacja = cor(dane_diabetes[, -ncol(dane_diabetes)], use = "complete.obs")
corrplot(korelacja, method = "color", type = "upper", addCoef.col = T,
         number.cex = 0.7)


#Wpływ poszczególnych zmiennych na zmienną Outcome
par(mfrow = c(3, 3), mar = c(4, 4, 2, 1))

for (i in seq_along(dane_diabetes[, -9])) {
  boxplot(dane_diabetes[, -9][[i]] ~ dane_diabetes$Outcome,
          main = names(dane_diabetes[, -9])[i],
          xlab = "Outcome",
          ylab = "")
}

par(mfrow = c(1, 1))


#=====================
#PRZYGOTOWANIE DANYCH
#=====================

#braki danych
colSums(is.na(dane_diabetes))

describe(dane_diabetes)
#występujące dziwne wartości 0, dla glukozy, insuliny, itd (równoważne z brakami danych)
zmienne_zero = c("Glucose", "BloodPressure", "SkinThickness",
                 "Insulin", "BMI")

dane_diabetes[zmienne_zero] = lapply(dane_diabetes[zmienne_zero], 
                                     function(x) ifelse(x == 0, NA, x))

colSums(is.na(dane_diabetes))

#uzupełnienie braków danych za pomocą knn (usunięcie skutkuje zbyt dużą utratą informacji)
set.seed(12345)
dane_diabetes = kNN(dane_diabetes, k = 5, imp_var = FALSE)

colSums(is.na(dane_diabetes))

describe(dane_diabetes)


#Funkcja do usuwania wartości odstających z wykorzystaniem przesunięcia
winsorize_boxplot = function(x) {
  q = quantile(x, c(0.25, 0.75), na.rm = TRUE)
  iqr = q[2] - q[1]
  lower = q[1] - 1.5 * iqr
  upper = q[2] + 1.5 * iqr
  pmin(pmax(x, lower), upper)
}


#usunięcie wartości odstających
dane_diabetes_wins = dane_diabetes
dane_diabetes_wins[, -9] = lapply(dane_diabetes[, -9], winsorize_boxplot)

#funkcja do porównania wykresów pudełkowych
porownaj_boxploty = function(x_org, x_wins, nazwa) {
  zakres = range(x_org, x_wins, na.rm = TRUE)
  
  par(mfrow = c(1, 2))
  boxplot(x_org,
          main = paste(nazwa, "– oryginalne"),
          ylim = zakres)
  
  boxplot(x_wins,
          main = "po winsoryzacji",
          ylim = zakres)
}

#wykresy przed i po usunięciu outlierów
#pregnancies
porownaj_boxploty(dane_diabetes$Pregnancies,
                  dane_diabetes_wins$Pregnancies,
                  "Pregnancies")

#glucose
porownaj_boxploty(dane_diabetes$Glucose,
                  dane_diabetes_wins$Glucose,
                  "Glucose")

#bloodpressure
porownaj_boxploty(dane_diabetes$BloodPressure,
                  dane_diabetes_wins$BloodPressure,
                  "BloodPressure")

#skinthickness
porownaj_boxploty(dane_diabetes$SkinThickness,
                  dane_diabetes_wins$SkinThickness,
                  "Skin")

#insulin
porownaj_boxploty(dane_diabetes$Insulin,
                  dane_diabetes_wins$Insulin,
                  "Insulin")

#bmi
porownaj_boxploty(dane_diabetes$BMI,
                  dane_diabetes_wins$BMI,
                  "BMI")

#diabetes pedigree function
porownaj_boxploty(dane_diabetes$DiabetesPedigreeFunction,
                  dane_diabetes_wins$DiabetesPedigreeFunction,
                  "DiabetesPedigreeFunction")

#age
porownaj_boxploty(dane_diabetes$Age,
                  dane_diabetes_wins$Age,
                  "Age")

par(mfrow = c(1, 1))


#funkcja do porównania wykresów gęstości
porownaj_gestosci = function(x_org, x_wins, nazwa) {
  zakres_x = range(x_org, x_wins, na.rm = TRUE)
  
  par(mfrow = c(1, 2))
  
  plot(
    density(x_org, na.rm = TRUE),
    xlim = zakres_x,
    main = paste(nazwa, "– oryginalne"),
    xlab = nazwa
  )
  
  plot(
    density(x_wins, na.rm = TRUE),
    xlim = zakres_x,
    main = "po winsoryzacji",
    xlab = nazwa
  )
}

#Wykresy gęstości przed i po
# pregnancies
porownaj_gestosci(dane_diabetes$Pregnancies,
                  dane_diabetes_wins$Pregnancies,
                  "Pregnancies")

# glucose
porownaj_gestosci(dane_diabetes$Glucose,
                  dane_diabetes_wins$Glucose,
                  "Glucose")

# blood pressure
porownaj_gestosci(dane_diabetes$BloodPressure,
                  dane_diabetes_wins$BloodPressure,
                  "BloodPressure")

# skin thickness
porownaj_gestosci(dane_diabetes$SkinThickness,
                  dane_diabetes_wins$SkinThickness,
                  "SkinThickness")

# insulin
porownaj_gestosci(dane_diabetes$Insulin,
                  dane_diabetes_wins$Insulin,
                  "Insulin")

# BMI
porownaj_gestosci(dane_diabetes$BMI,
                  dane_diabetes_wins$BMI,
                  "BMI")

# diabetes pedigree function
porownaj_gestosci(dane_diabetes$DiabetesPedigreeFunction,
                  dane_diabetes_wins$DiabetesPedigreeFunction,
                  "DiabetesPedigreeFunction")

# age
porownaj_gestosci(dane_diabetes$Age,
                  dane_diabetes_wins$Age,
                  "Age")

par(mfrow=c(1,1))


#korelacja zmiennych po usunięciu outlierów
korelacja_wins = cor(dane_diabetes_wins[, -9], use = "complete.obs")
corrplot(korelacja_wins, method = "color", type = "upper")


#podział na zbiór uczący i testowy
set.seed(12345)

indeks_train = sample(
  seq_len(nrow(dane_diabetes_wins)),
  size = 0.8 * nrow(dane_diabetes_wins)
)

train = dane_diabetes_wins[indeks_train, ]
test  = dane_diabetes_wins[-indeks_train, ]

prop.table(table(train$Outcome))
prop.table(table(test$Outcome))


#balansowanie zbioru
set.seed(12345)
nrow(train)
dane_diabetes_bal = ovun.sample(Outcome ~., data = train, method = "over")$data
nrow(dane_diabetes_bal)
prop.table(table(dane_diabetes_bal$Outcome))


#funkcja licząca miary klasyfikacji
calc_metrics = function(true, pred, model_name, set_name) {
  cm = confusionMatrix(pred, true, positive = "1")
  
  data.frame(
    Model = model_name,
    Set = set_name,
    Accuracy = round(cm$overall["Accuracy"], 5),
    Sensitivity = round(cm$byClass["Sensitivity"], 5),
    Specificity = round(cm$byClass["Specificity"], 5)
  )
}


#===========================
#MODEL SVM - Jądro radialne
#===========================

results = data.frame()

model_svm = svm(Outcome ~., data = train, kernel = "radial",
                probability = T)

pred_train_svm = predict(model_svm, newdata = train)
pred_test_svm = predict(model_svm, newdata = test)

results = rbind(results,
                calc_metrics(train$Outcome, pred_train_svm, "SVM_Radialne", "Train"),
                calc_metrics(test$Outcome, pred_test_svm, "SVM_Radialne", "Test")
)
rownames(results) = NULL
results

#ROC
prob_test_svm = predict(model_svm, newdata = test, decision.values = TRUE, probability = TRUE)
roc_test = roc(test$Outcome, attr(prob_test_svm, "probabilities")[,2])

plot(roc_test, main = "ROC SVM RBF - Test")
auc(roc_test)


#========================
#INTERPRETOWALNOŚĆ MODELU
#========================


#PCP - ceteris paribus
explain_svm = explain(model = model_svm,
                      data = train[,-9],
                      y = train$Outcome,
                      type = "classification",
                      label = "SVM Radial")

obs = train[10,]
obs

#pregnancies
pcp_svm_pregnancies = predict_profile(explainer = explain_svm,
                                      new_observation = obs)
plot(pcp_svm_pregnancies, variables = c("Pregnancies"))

#glucose
pcp_svm_glucose = predict_profile(explainer = explain_svm,
                                  new_observation = obs)
plot(pcp_svm_glucose, variables = c("Glucose"))

#blood pressure
pcp_svm_blood = predict_profile(explainer = explain_svm,
                                new_observation = obs)
plot(pcp_svm_blood, variables = c("BloodPressure"))

#skin thickness
pcp_svm_skin = predict_profile(explainer = explain_svm,
                               new_observation = obs)
plot(pcp_svm_skin, variables = c("SkinThickness"))

#insulin
pcp_svm_insulin = predict_profile(explainer = explain_svm,
                                  new_observation = obs)
plot(pcp_svm_insulin, variables = c("Insulin"))

#bmi
pcp_svm_bmi = predict_profile(explainer = explain_svm,
                              new_observation = obs)
plot(pcp_svm_bmi, variables = c("BMI"))

#diabetes pedigree function
pcp_svm_pedFun = predict_profile(explainer = explain_svm,
                                 new_observation = obs)
plot(pcp_svm_pedFun, variables = c("DiabetesPedigreeFunction"))

#age
pcp_svm_age = predict_profile(explainer = explain_svm,
                              new_observation = obs)
plot(pcp_svm_age, variables = c("Age"))



#PDP - wykresy częściowe zmiennej

pdp_svm_pregnancies = model_profile(explainer = explain_svm, variables = "Pregnancies")
plot(pdp_svm_pregnancies)

pdp_svm_glucose = model_profile(explainer = explain_svm, variables = "Glucose")
plot(pdp_svm_glucose)

pdp_svm_bloodpr = model_profile(explainer = explain_svm, variables = "BloodPressure")
plot(pdp_svm_bloodpr)

pdp_svm_skin = model_profile(explainer = explain_svm, variables = "SkinThickness")
plot(pdp_svm_skin)

pdp_svm_insulin = model_profile(explainer = explain_svm, variables = "Insulin")
plot(pdp_svm_insulin)

pdp_svm_bmi = model_profile(explainer = explain_svm, variables = "BMI")
plot(pdp_svm_bmi)

pdp_svm_pedFun = model_profile(explainer = explain_svm, variables = "DiabetesPedigreeFunction")
plot(pdp_svm_pedFun)

pdp_svm_age = model_profile(explainer = explain_svm, variables = "Age")
plot(pdp_svm_age)



#Wartości SHAP
obs

predict(model_svm, obs, probability = T)

set.seed(12345)
shap_svm = predict_parts(explainer = explain_svm, 
                         new_observation = obs, 
                         type = "shap")
plot(shap_svm, show_boxplots = FALSE)


#===========================
#MODEL Drzea decyzyjnego
#===========================
# Budowa modelu na zbiorze zbalansowanym
model_tree = rpart(Outcome ~ ., 
                   data = dane_diabetes_bal, 
                   method = "class")

# Wizualizacja
fancyRpartPlot(model_tree, sub = NULL, main = "Drzewo decyzyjne - Klasyfikacja Cukrzycy")

#========================
#INTERPRETOWALNOŚĆ MODELU
#========================

# Predykcja dla drzewa
pred_train_tree = predict(model_tree, newdata = train, type = "class")
pred_test_tree = predict(model_tree, newdata = test, type = "class")

# Dodanie wyników do tabeli zbiorczej
results = rbind(results,
                calc_metrics(train$Outcome, pred_train_tree, "Drzewo_Decyzyjne", "Train"),
                calc_metrics(test$Outcome, pred_test_tree, "Drzewo_Decyzyjne", "Test")
)

# Krzywa ROC dla Drzewa
prob_test_tree = predict(model_tree, newdata = test, type = "prob")
roc_tree = roc(test$Outcome, prob_test_tree[,2])
plot(roc_tree, add = TRUE, col = "red", lty = 2) 

# Interpretowalność Drzewa (Ważność zmiennych)
vip(model_tree, num_features = 8, geom = "point") + 
  theme_minimal() + labs(title = "Ważność zmiennych - Drzewo Decyzyjne")

#===========================
#MODEL Lasu Losowego
#===========================

set.seed(12345)
model_rf = randomForest(Outcome ~ ., 
                        data = dane_diabetes_bal, 
                        ntree = 500, 
                        importance = TRUE)

# Predykcja
pred_train_rf = predict(model_rf, newdata = train)
pred_test_rf = predict(model_rf, newdata = test)

# Dodanie wyników do tabeli
results = rbind(results,
                calc_metrics(train$Outcome, pred_train_rf, "Random_Forest", "Train"),
                calc_metrics(test$Outcome, pred_test_rf, "Random_Forest", "Test")
)

# ROC dla Lasu Losowego
prob_test_rf = predict(model_rf, newdata = test, type = "prob")
roc_rf = roc(test$Outcome, prob_test_rf[,2])
plot(roc_rf, add = TRUE, col = "blue")
legend("bottomright", legend=c("SVM", "Drzewo", "RF"), col=c("black", "red", "blue"), lty=1:2)

#========================
#INTERPRETOWALNOŚĆ MODELU
#========================

explain_rf = explain(model = model_rf,
                     data = train[,-9],
                     y = as.numeric(train$Outcome)-1,
                     label = "Random Forest")

# SHAP dla Lasu Losowego dla tej samej obserwacji co w SVM
shap_rf = predict_parts(explainer = explain_rf, 
                        new_observation = obs, 
                        type = "shap")
plot(shap_rf)

# Wykres częściowej zależności (PDP) dla najważniejszej zmiennej 
pdp_rf_glucose = model_profile(explainer = explain_rf, variables = "Glucose")
plot(pdp_rf_glucose)

#========================
#PORÓWNANIE MODELI I PODSUMOWANIE
#========================

# Wyświetlenie końcowej tabeli wyników (Tylko zbiór testowy)
porownanie_final = results[results$Set == "Test", ]
print("Porównanie jakości modeli na zbiorze testowym:")
print(porownanie_final)

# Porównanie wykresów


#Porównanie miar jakości modelu
porownanie_final = results[results$Set == "Test", ]
porownanie_final = unique(porownanie_final)

dane_wykres = as.matrix(porownanie_final[, c("Accuracy", "Sensitivity", "Specificity")])

rownames(dane_wykres) = porownanie_final$Model
rownames(dane_wykres) = gsub("SVM_Radialne", "SVM (Radialne)", rownames(dane_wykres))
rownames(dane_wykres) = gsub("Drzewo_Decyzyjne", "Drzewo Decyzyjne", rownames(dane_wykres))
rownames(dane_wykres) = gsub("Random_Forest", "Las Losowy", rownames(dane_wykres))

colnames(dane_wykres) = c("Dokładność", "Czułość", "Specyficzność")

par(mar = c(6, 4, 4, 2)) 
barplot(t(dane_wykres), 
        beside = TRUE, 
        col = c("grey", "red", "blue"), 
        main = "Porównanie miar jakości modeli",
        ylab = "Wartość",
        ylim = c(0, 1.1),
        las = 1)

legend("top", 
       legend = colnames(dane_wykres), 
       fill = c("grey", "red", "blue"),
       bty = "n", 
       horiz = TRUE,
       cex = 0.9)
#Zbiorcze zestawienie krzywych ROC
plot(roc_test, col = "black", lwd = 2, main = "Zbiorcze zestawienie krzywych ROC")
plot(roc_tree, add = TRUE, col = "red", lty = 2, lwd = 2)
plot(roc_rf, add = TRUE, col = "blue", lwd = 2)
abline(a = 0, b = 1, lty = 3, col = "grey")
legend("bottomright", 
       legend = c(paste("SVM (AUC:", round(auc(roc_test), 3), ")"), 
                  paste("Drzewo (AUC:", round(auc(roc_tree), 3), ")"), 
                  paste("Las Losowy (AUC:", round(auc(roc_rf), 3), ")")), 
       col = c("black", "red", "blue"), 
       lty = c(1, 2, 1), 
       lwd = 2, cex = 0.8, bty = "n")