/
============================================================
 OPTION PRICER IN Q/KDB+
 - Implements Black-Scholes analytical pricing, Monte Carlo
   simulation, Greeks calculation and implied volatility solving
    for European call and put options.

 - Demonstrates q's vectorisation by pricing across a full
   contracts table in a single expression.

 - Parameters used throughout:
   S     - current underlying price
   K     - strike price
   T     - time to maturity in years
   r     - risk-free interest rate
   sigma - volatility of the underlying
============================================================




============================================================
 NORMAL DISTRIBUTION FUNCTIONS
- ncdf: cubic-logistic approximation to the standard normal CDF
        max error ~0.00015, sufficient for option pricing
- npdf: exact standard normal PDF, used analytically in Greeks
- pi:   defined as acos[-1] since q has no built-in pi constant
============================================================
\
ncdf:{ a:1.59708; b:0.07095; 1%1+exp neg (a*x)+ b*x xexp 3}
npdf:{(exp neg 0.5*x*x)% sqrt 2*pi}
pi:acos -1





/
============================================================
 BLACK-SCHOLES PRICING
- d1 and d2 are the standard Black-Scholes intermediate terms
- d1 ~ log-moneyness adjusted for drift and vol
- d2 ~ d1 shifted by one vol unit, represents risk-neutral
       probability of expiring in the money
- All functions are atomic so they vectorise automatically
  across table columns with no change to the code
============================================================
\
.bs.d1:{[S;K;T;r;sigma] ((log (S%K))+T*r+(sigma xexp 2)%2)%sigma*sqrt T}
.bs.d2:{[S;K;T;r;sigma] .bs.d1[S;K;T;r;sigma]-sigma*sqrt T}

.bs.call:{[S;K;T;r;sigma] C:(S*ncdf[.bs.d1[S;K;T;r;sigma]])-K*ncdf[.bs.d2[S;K;T;r;sigma]]*exp neg r*T;C}
.bs.put:{[S;K;T;r;sigma] P:(K*ncdf[neg .bs.d2[S;K;T;r;sigma]]*exp neg r*T)-S*ncdf[neg .bs.d1[S;K;T;r;sigma]]}





/
============================================================
 GREEKS - option price sensitivities
 delta:      rate of change of price with respect to S,
             call delta in [0,1], put delta in [-1,0]
 gamma:      rate of change of delta with respect to S,
             identical for calls and puts
 vega_scaled: price change per 1% change in vol (display)
 vega_raw:   price change per unit change in vol (used in
             Newton-Raphson IV solver)
 theta:      price decay per calendar day
             almost always negative - time value erodes
 rho:        price change per 1% change in interest rate
============================================================
\
.greeks.delta_call:{[S;K;T;r;sigma] ncdf[.bs.d1[S;K;T;r;sigma]]} 
.greeks.delta_put:{[S;K;T;r;sigma] ncdf[.bs.d1[S;K;T;r;sigma]]-1} 

.greeks.gamma:{[S;K;T;r;sigma] npdf[.bs.d1[S;K;T;r;sigma]]%S*sigma*sqrt T} 

.greeks.vega_scaled:{[S;K;T;r;sigma] (npdf[.bs.d1[S;K;T;r;sigma]]*S*sqrt T)%100} 
.greeks.vega_raw:{[S;K;T;r;sigma] npdf[.bs.d1[S;K;T;r;sigma]]*S*sqrt T}

.greeks.theta_call:{[S;K;T;r;sigma] (((neg S*npdf[.bs.d1[S;K;T;r;sigma]]*sigma)%2*sqrt T )-r*K*ncdf[.bs.d2[S;K;T;r;sigma]]*exp neg r*T)%365} 
.greeks.theta_put:{[S;K;T;r;sigma]  (((neg S*npdf[.bs.d1[S;K;T;r;sigma]]*sigma)%2*sqrt T)+r*K*ncdf[neg .bs.d2[S;K;T;r;sigma]]*exp neg r*T)%365} 

.greeks.rho_call:{[S;K;T;r;sigma] (K*T*ncdf[.bs.d2[S;K;T;r;sigma]]*exp neg r*T)%100}
.greeks.rho_put:{[S;K;T;r;sigma] (neg K*T*ncdf[neg .bs.d2[S;K;T;r;sigma]]*exp neg r*T)%100}





/
============================================================
 MONTE CARLO SIMULATION
 - boxmuller: Generates N standard normal random variables, 
              maps uniformly distributed Cartesian coordinates (U1,U2) to polar coordinates, 
              where R=[-2ln(U1)]^-1/2 is the radial distance and theta=2*pi*U2 is the unifrom angle
 - GBM:       Applies one step of Geometric Brownian Motion
              Drift term: (r - 0.5*sigma^2)*dt
              Diffusion term: sigma*sqrt(dt)*Z
              Vectorises automatically across a matrix of Z values
 - call/put:  Simulates N paths of 252 daily steps
              Prices by averaging discounted terminal payoffs
              Accuracy improves with N - use 10000+ in practice
============================================================
\
.mc.boxmuller:{[n] U1:n?1.0; U2:n?1.0; (sqrt neg 2* log U1)*cos 2*pi*U2 } 
.mc.GBM:{[T;r;sigma;x] dt:T%252; exp (dt*(r- 0.5*sigma*sigma))+sigma*x*sqrt dt}

.mc.call:{[S;K;T;r;sigma;N] 
 Z:(N;252)#.mc.boxmuller[N*252]; 
 M:.mc.GBM[T;r;sigma] Z; 
 ST: S* prd each M; 
 payoffs:0|ST-K; 
 (exp neg r*T)* avg payoffs}

.mc.put:{[S;K;T;r;sigma;N]
 Z:(N;252)#.mc.boxmuller[N*252]; 
 M:.mc.GBM[T;r;sigma] Z; 
 ST: S* prd each M; 
 payoffs:0|K-ST; 
 (exp neg r*T)* avg payoffs}





/
============================================================
 CALL CONTRACTS TABLE
 - Generates a randomised book of sz option contracts
 - Demonstrates q vectorisation - bs and mc pricing applied
   across all rows simultaneously using the each ' iterator
 - Accuracy column shows percentage difference between
   analytical and simulation prices - typically within 1-3% for 10,000 simulated price paths
\
mkcontracts:{[sz;tickers] 
 sym:sz?tickers;
 K:90.0+(sz?2001)%100; 
 S:sz#100; 
 T:sz?0.5 0.75 1.0 1.25 1.5; 
 r:0.05; 
 sigma:0.10+(sz?2001)%10000;
 contracts:([] sym; S; K; T; r; sigma);
 contracts: update bs_price:.bs.call[S;K;T;r;sigma] from contracts;
 contracts: update mc_price:.mc.call'[S;K;T;r;sigma;100000] from contracts;
 contracts: update accuracy_pcntg:100*abs (bs_price-mc_price)%bs_price from contracts;
 contracts: update moneyness:?[(S%K)>1.10; `deepITM;
                             ?[(S%K)>1.05; `ITM;
                             ?[(S%K)>0.95;`ATM;
                             ?[(S%K)>0.90;`OTM;
                             `deepOTM]]]] from contracts;
 contracts}





/
============================================================
 IMPLIED VOLATILITY SOLVER
 - Uses Newton-Raphson iteration to find the volatility that
   makes the Black-Scholes price match the observed market price
 - Vega_raw provides the derivative d(price)/d(sigma) needed
   for each Newton step: sigma_new = sigma - (bs - market) / vega
 - Converges from initial guess of 0.3 (30%) using Over /
   which iterates until the result stops changing
 ============================================================
\
.iv.solve_call:
 {[S;K;T;r;market_price] 
 step:{[S;K;T;r;sigma;market_price] 
 sigma-(.bs.call[S;K;T;r;sigma]- market_price)%.greeks.vega_raw[S;K;T;r;sigma]}[S;K;T;r;;market_price];
 step/[0.3]}

.iv.solve_put:
 {[S;K;T;r;market_price] 
 step:{[S;K;T;r;sigma;market_price] 
 sigma-(.bs.put[S;K;T;r;sigma]- market_price)%.greeks.vega_raw[S;K;T;r;sigma]}[S;K;T;r;;market_price];
 step/[0.3]}





/
============================================================
 DEMO
  - for example, run with: .demo.run[100;100;1;0.05;0.2]
    for  S=100, K=100, T=1yr, r=5%, sigma=20%
============================================================
\
.demo.run:{[S;K;T;r;sigma]

    show "-----------------------------------------------------------------------";
    show "--- [1] BLACK SCHOLES PRICING ---";
    show "-----------------------------------------------------------------------";
    show `BlackScholes_call`BlackScholes_put!(
        .bs.call[S;K;T;r;sigma];
        .bs.put[S;K;T;r;sigma]);
    
    show "-----------------------------------------------------------------------";
    show "--- [2] GREEKS ---";
    show "-----------------------------------------------------------------------";
    show `delta_call`delta_put`gamma`vega`theta_call`theta_put`rho_call`rho_put!(
        .greeks.delta_call[S;K;T;r;sigma];
        .greeks.delta_put[S;K;T;r;sigma];
        .greeks.gamma[S;K;T;r;sigma];
        .greeks.vega_scaled[S;K;T;r;sigma];
        .greeks.theta_call[S;K;T;r;sigma];
        .greeks.theta_put[S;K;T;r;sigma];
        .greeks.rho_call[S;K;T;r;sigma];
        .greeks.rho_put[S;K;T;r;sigma]);

    show "-----------------------------------------------------------------------";
    show "--- [3] MONTE CARLO VALIDATION ---";
    show "-----------------------------------------------------------------------";
    show `MonteCarlo_call`MonteCarlo_put`BS_call`accuracy!(
        .mc.call[S;K;T;r;sigma;30000];
        .mc.put[S;K;T;r;sigma;30000];
        .bs.call[S;K;T;r;sigma];
        100*abs(.mc.call[S;K;T;r;sigma;30000]-.bs.call[S;K;T;r;sigma])%.bs.call[S;K;T;r;sigma]);

    show "-----------------------------------------------------------------------";
    show "--- [4] CONTRACTS TABLE ---";
    show "-----------------------------------------------------------------------";
    show contracts: mkcontracts[10;`aapl`goog`ibm`msft`tsla];

    show "-----------------------------------------------------------------------";
    show "--- [5] IMPLIED VOLATILITY ---";
    show "-----------------------------------------------------------------------";
    show `ImpliedVol_call`ImpliedVol_put!(
        .iv.solve_call[S;K;T;r;10.45502];
        .iv.solve_put[S;K;T;r;5.577967]);}
