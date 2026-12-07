import pandas as pd
import matplotlib.pyplot as plt
import scienceplots

plt.style.use("science ")



data = pd.read_csv("one_d_iron_solution.csv")
print(data.head(5))