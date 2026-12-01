"""Frozen linear-age logistic model for survey-reported AMD."""
import math

COEFFICIENTS = {
    "const": -9.6317,
    "age": 0.0945,
    "male": -0.4657,
    "smoke_former": 0.3070,
    "smoke_current": 0.1179,
    "obesity": 0.1668,
    "hypertension": -0.0185,
    "diabetes": 0.0890,
    "dyslipidemia": 0.2686,
}


def amd_risk_logit(age, male=0, smoke_former=0, smoke_current=0, obesity=0,
                  hypertension=0, diabetes=0, dyslipidemia=0):
    c = COEFFICIENTS
    return (c["const"] + c["age"] * age + c["male"] * male
            + c["smoke_former"] * smoke_former + c["smoke_current"] * smoke_current
            + c["obesity"] * obesity + c["hypertension"] * hypertension
            + c["diabetes"] * diabetes + c["dyslipidemia"] * dyslipidemia)


def amd_risk_prob(age, **kwargs):
    lp = max(-700.0, min(700.0, amd_risk_logit(age, **kwargs)))
    return 1.0 / (1.0 + math.exp(-lp))


if __name__ == "__main__":
    print("70y M former/obese/HTN/highchol:", amd_risk_prob(
        age=70, male=1, smoke_former=1, obesity=1, hypertension=1, dyslipidemia=1))
    print("55y F healthy:", amd_risk_prob(age=55))
