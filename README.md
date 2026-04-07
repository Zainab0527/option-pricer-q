# Option Pricer in q/KDB+

A European option pricer built in q/KDB+, implementing Black-Scholes analytical pricing, 
Monte Carlo simulation, Greeks calculation and implied volatility solving.

## Overview

This project reimplements a Python option pricer in q to demonstrate the power of 
vectorised, column-oriented computing for financial calculations. The same functions 
that price one contract price an entire book simultaneously with no code changes — 
a direct consequence of q's atomic function model.

## Components

- **Black-Scholes pricing** — analytical call and put pricing using a cubic-logistic 
  normal CDF approximation and exact normal PDF
- **Greeks** — Delta, Gamma, Vega, Theta, Rho for calls and puts
- **Monte Carlo simulation** — 100,000 path simulation using Box-Muller transform 
  and Geometric Brownian Motion
- **Implied volatility solver** — Newton-Raphson iteration using Over convergence
- **Contracts table** — vectorised pricing across a randomised book of contracts
- **Demo** — full end-to-end demonstration

## Usage

Open a q session and load the script:
```q
\l option_pricer.q
.demo.run[100;100;1;0.05;0.2]
```

## Parameters

- `S` — current underlying price
- `K` — strike price  
- `T` — time to maturity in years
- `r` — risk-free interest rate
- `sigma` — volatility of the underlying
