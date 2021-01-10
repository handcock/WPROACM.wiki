December 30, 2020

# **Notes on** **estimating excess deaths during the COVID-19 pandemic using all-cause of mortality data**

by

## Bart Blackburn and Mark S. Handcock

These notes provide technical details on the statistical methods used to
estimate excess deaths in WPR Member States during the COVID-19 pandemic
using all-cause of mortality data.

We consider the case where we have multiple time-series of all-cause
mortality counts from each member state for each week from January 1,
2015 to a recent date. For some states we will have only monthly data,
for which much of the description below maintains with natural changes.
We consider the case where we have separate *reported* counts for each
sex and age group (typically, five-year age groups).

The primary objective is to estimate the *expected all-cause mortality*
counts for each week starting at January 1, 2020 onward in the
counter-factual situation where there had not been a pandemic. The
*excess mortality* is defined to be the difference between the reported
counts and expected counts for that week.

*Current Model*

To fix ideas, consider the case of females, aged 65-74 years in
Australia. Let <img src="https://render.githubusercontent.com/render/math?math=y_{t}"> be the count for week <img src="https://render.githubusercontent.com/render/math?math=t = 1,\ldots,T"> with
<img src="https://render.githubusercontent.com/render/math?math=t = 1,\ldots,\ 260"> being the period January 1, 2015 to December
31st, 2020. We model <img src="https://render.githubusercontent.com/render/math?math=y_{t}"> as a random variable following a
negative-binomial distribution with mean parameter <img src="https://render.githubusercontent.com/render/math?math=\lambda_{t}">. We
make this choice rather than a Poisson distribution to account for
overdispersion in the counts. The overdispersion parameter is itself
estimated from the data and the mean parameters <img src="https://render.githubusercontent.com/render/math?math=\lambda_{t}"> are
modelled as

\ \ \ \ \ \ \ \ \ \ <img src="https://render.githubusercontent.com/render/math?math=\log\ \lambda_{t}\  = c\left( t \right) %2B\text{trend}\left( t \right) \%2B X_{t}\beta">

where <img src="https://render.githubusercontent.com/render/math?math=c\left( t \right)"> represents the annual cycle in all-cause
mortality and <img src="https://render.githubusercontent.com/render/math?math=trend\left( t \right)">is the curvilinear trend
of all-cause mortality over time. The annual cycle <img src="https://render.githubusercontent.com/render/math?math=c\left( t \right)">
is modeled as a cyclic cubic spline function (Wegman and Wright 1983) of
time with a period of 52 weeks (that is,
<img src="https://render.githubusercontent.com/render/math?math=c\left( t \right) = \ c\left( t\ \  %2B \ \  52 \right)">). A spline is a piecewise
polynomial. Conceptually, one can imagine a high-degree polynomial
capable of crossing through every data point. Such a polynomial would
likely overfit the observed data, meaning it may not predict well using
new data. Splines allow many low-degree (degree three, in this case)
polynomials to fit the data in pieces. This achieves a good fit to the
data without the risk of overfitting.

Specifically, <img src="https://render.githubusercontent.com/render/math?math=c_{t}"> is modeled as a piecewise cubic polynomial that
has a continuous second derivative, is continuous, has continuous
<img src="https://render.githubusercontent.com/render/math?math=1^{\text{st}}"> and <img src="https://render.githubusercontent.com/render/math?math=2^{\text{nd}}"> derivatives at 52 week cycles and
best fits the recorded all-cause mortality while being smooth. The
specific criterion for the last feature is to choose <img src="https://render.githubusercontent.com/render/math?math=c_{t}"> to minimize
the penalized square error (PSE):

<img src="https://render.githubusercontent.com/render/math?math=PSE_{\tau}\left( c \right) = log-restricted-likelihood\ \left( y,X,\ t = 1,\ldots,\ T \right)\ \ \  %2B\ \ \ \ \tau\int_{0}^{52}{c^{''}\left\lbrack s \right\rbrack^{2}}ds\ \ \ \ \ \ \ \ \ \ \ \tau\  > \ 0">

where <img src="https://render.githubusercontent.com/render/math?math=c^{''}\left\lbrack s \right\rbrack"> is the <img src="https://render.githubusercontent.com/render/math?math=2^{\text{nd}}">
derivative of <img src="https://render.githubusercontent.com/render/math?math=c\left\lbrack s \right\rbrack"> and <img src="https://render.githubusercontent.com/render/math?math=\tau"> is a smoothing
parameter, chosen to balance the closeness of fit to the recorded counts
(the first term) with the smoothness of <img src="https://render.githubusercontent.com/render/math?math=c\left\lbrack s \right\rbrack">
(the second term). Hence, choosing the function
<img src="https://render.githubusercontent.com/render/math?math=c\left\lbrack s \right\rbrack"> that minimizes
<img src="https://render.githubusercontent.com/render/math?math=\text{PSE}_{\tau}\left( c \right)"> provides a balanced representation
of the annual cycle. It prioritizes smoothness of
<img src="https://render.githubusercontent.com/render/math?math=c\left\lbrack s \right\rbrack"> over the closeness of fit of
<img src="https://render.githubusercontent.com/render/math?math=c\left\lbrack s \right\rbrack"> to the recorded all-cause mortality.
Note that the traditional estimator, <img src="https://render.githubusercontent.com/render/math?math=c\left\lbrack s \right\rbrack">, is
the minimizer with <img src="https://render.githubusercontent.com/render/math?math=\tau = 0">, that is, with no penalty for lack of
smoothness. The choice of <img src="https://render.githubusercontent.com/render/math?math=\tau"> is subjective. In this work we choose
to maximize the ability to predict unrecorded all-cause mortality
counts. Specifically, we use Generalized Cross Validation (GCV) (Craven
and Wahba 1979) to choose, and the R package mgcv by Simon Wood for
analysis (Wood 2004, Wood 2017). The annual cycle so obtained is the
optimal smoothest annual cycle chosen to maximize the likelihood of the
observed all-causes mortality.

A similar approach is taken to the curvilinear trend
<img src="https://render.githubusercontent.com/render/math?math=\text{trend}\left( t \right)."> It is modeled as a (non-cyclic) cubic
spline function, specifically, as a piecewise cubic polynomial that has
a continuous second derivative, is continuous, and best fits the
recorded all-cause mortality while being smooth. The specific criterion
for the last feature is to choose <img src="https://render.githubusercontent.com/render/math?math=\text{trend}\left( t \right)\ "> to
minimize the penalized square error (PSE):

<img src="https://render.githubusercontent.com/render/math?math=">\text{PSE}_{\gamma}\left( \text{trend} \right) = \log\text{-}\text{restricted}\text{-}\text{likelihood}\ \left( y,X,\ t = 1,\ldots,\ T \right) %2B \gamma\int_{0}^{260}{\text{trend}^{''}\left\lbrack t \right\rbrack^{2}}\text{dt}\text{\ \ \ \ \ \ \ \ \ \ \ }\gamma\  > \ 0">

where <img src="https://render.githubusercontent.com/render/math?math=\text{trend}^{''}\left\lbrack t \right\rbrack"> is the
<img src="https://render.githubusercontent.com/render/math?math=2^{\text{nd}}"> derivative of <img src="https://render.githubusercontent.com/render/math?math=\text{trend}\left( t \right)\ ">and
<img src="https://render.githubusercontent.com/render/math?math=\gamma"> is a smoothing parameter, chosen to balance the closeness of
fit to the recorded counts (the first term) with the smoothness of
<img src="https://render.githubusercontent.com/render/math?math=\text{trend}\left( t \right)"> (the second term). Hence, choosing the
function <img src="https://render.githubusercontent.com/render/math?math=\text{trend}\left( t \right)"> that minimizes
<img src="https://render.githubusercontent.com/render/math?math=\text{PSE}_{\gamma}\left( \text{trend} \right)"> provides a balanced
representation of the trend. It prioritizes smoothness of
<img src="https://render.githubusercontent.com/render/math?math=\text{trend}\left( t \right)\ ">over the closeness of fit of
<img src="https://render.githubusercontent.com/render/math?math=\text{trend}\left( t \right)\ ">to the recorded all-cause mortality.
Note that the traditional estimator, <img src="https://render.githubusercontent.com/render/math?math=\text{trend}\left( t \right)">, is
the minimizer with <img src="https://render.githubusercontent.com/render/math?math=\gamma = 0">, that is, with no penalty for lack of
smoothness. Like <img src="https://render.githubusercontent.com/render/math?math=\tau,"> the choice of <img src="https://render.githubusercontent.com/render/math?math=\gamma"> is subjective. As for
the annual cycle, we choose to maximize the ability to predict
unrecorded all-cause mortality counts by using the Generalized Cross
Validation criterion. The model allows for arbitrary time-varying
covariates, <img src="https://render.githubusercontent.com/render/math?math=X_{t}."> Including both the date and period allows for the
model to detect trends across years and within years.

~~Poisson~~ Negative-binomial regression is a natural choice in that we
are seeking to estimate the death count during any time frame.
Negative-binomial is preferred to Poisson regression because it allows
for overdispersion, and it can also account for instances of low or zero
counts without issue.

This particular negative-binomial regression model is a generalized
additive model (GAM) in that it uses smoothing functions for the
predictor variables. Since the date and period are input as discrete
values, they are smoothed using cubic splines, a common smoothing
technique. The parameters <img src="https://render.githubusercontent.com/render/math?math=\beta"> and the splines themselves are found
through restricted maximum likelihood estimation (REML). GAMs are a type
of generalized linear model, which are generalizations of ordinary
linear regression that allow for the response variable to have error
distributions other than the normal distribution (in this case, the
negative-binomial distribution).

At the moment, this model is very simple in that it uses no other
information outside of sex, age-group, and time/date. Once more data
becomes readily available, such as flu counts, the model can easily be
extended to incorporate it. There are also other ways to enhance the
model, such as considering negative-binomial regression for the case of
overdispersion or using hierarchical models for sharing information
across groupings. As such, this preliminary approach should serve as a
strong starting point.

The expected is then forecast stochastically to represent the
uncertainty in the estimate of the expected. Thus, the statistical
significance of the observed can be determined (i.e., if it is a
substantial increase or decrease from the baseline). One detail of the
forecast is that it is an average over the sampling distribution of the
parameter estimates. This is a simple way to account for uncertainty in
our model for the expected deaths in addition to the sampling variation
of the counts for given model parameters. We prefer this to a formal
Bayesian model due to its simplicity.

For the moment, models are fit separately to each sex and each age-group
and each state. It is possible to improve the estimation by using
information from both sexes and multiple age groups simultaneously.
However, this is a bias-variance trade-off that can be explored.

For countries with missing (pandemic) weeks we can stochastically
interpolate using simple time-series models. If there are significant
missing weeks we will use a negative-binomial model like the above to
stochastically interpolate.

An issue that may be important is to adjust for reporting delay (mainly
an issue for recent weeks). To do this information is needed on the
reporting delay. In the US, the NCHS reports deaths as they are received
from the states and processed; counts of deaths from recent weeks are
highly incomplete, reflecting delays in reporting. These "provisional"
counts are updated regularly for past weeks, and the counts are not
finalized until more than a year after the deaths occur. The estimate of
completeness is based on the number of weeks that passed between the
week in which the data set was obtained and the week in which the death
occurred. We can model this relationship and use it to adjust the
estimates, if necessary.

*Validation*

The model attempts to forecast all-cause mortality counts for each week
of 2020, assuming no pandemic has occurred. Since the discrepancy
between actual counts and expected counts is the sought after estimate
of excess mortality in 2020, it is vital the model makes accurate
predictions. One way to validate the accuracy of the model is to use it
to predict the number of all-cause deaths during 2019, a year in which
there would be no 'excess' mortality. The model is trained on data from
January 1, 2015 through December 31, 2018, and then predictions are made
on a weekly basis for 2019. The closer the predicted counts are to the
observed counts, the better the model is performing.

The goal of the method is to construct intervals of values for excess
deaths that include the

The model has been validated across all age groups, genders, and
countries, but to keep with the example used earlier of females aged
65-74 years in Australia, we present those results. Figure 1 below shows
the 95% prediction intervals for the current model ("spline") as well as

for an exponential smoothing model ("ETS") and the weekly average. The
actual weekly counts are denoted by the black dots, showing that the
spline model fails to capture the true count just twice (including once
by a hair) out of 53 periods (96% accurate). Compare this with the ETS
model which captures the actual count within its 95% prediction interval
43 of 53 times (81% accurate). The weekly average fairs far worse. As is
evident from Figure 1, the lengths of the spline intervals are on par
with the lengths of the ETS intervals, meaning the higher accuracy of
the spline model is not because it casts a wider range of predictions.

The accuracy of the current model is not solely for the females aged
65-74. Table 1 shows percent accuracy (i.e., how often the prediction
interval contains the actual value) for each Australian demographic
breakdown. The spline model significantly outperforms the ETS and weekly
average across all genders and age categories.

%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > **Country /  | > **Average    | > **ETS (PI    | > **spline (PI |
| > Age group**  | > (PI %)**     | > %)**         | > %)**         |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Female  | > 49           | > 75           | > 92           |
| > 0-44         |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Female  | > 55           | > 75           | > 92           |
| > 45-64        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Female  | > 38           | > 81           | > 96           |
| > 65-74        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Female  | > 64           | > 74           | > 94           |
| > 75-84        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Female  | > 66           | > 70           | > 98           |
| > 85 and over  |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Female  | > 60           | > 77           | > 98           |
| > Total        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Male    | > 53           | > 77           | > 91           |
| > 0-44         |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Male    | > 66           | > 70           | > 98           |
| > 45-64        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Male    | > 62           | > 64           | > 94           |
| > 65-74        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Male    | > 49           | > 66           | > 94           |
| > 75-84        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Male 85 | > 45           | > 66           | > 94           |
| > and over     |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Male    | > 47           | > 74           | > 96           |
| > Total        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Total   | > 53           | > 70           | > 89           |
| > 0-44         |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Total   | > 55           | > 75           | > 94           |
| > 45-64        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Total   | > 57           | > 79           | > 98           |
| > 65-74        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Total   | > 49           | > 64           | > 91           |
| > 75-84        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Total   | > 57           | > 72           | > 96           |
| > 85 and over  |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Total   | > 51           | > 68           | > 100          |
| > Total        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > median %     | > 54           | > 73           | > 94           |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > mean %       | > 54           | > 72           | > 95           |
%2B----------------%2B----------------%2B----------------%2B----------------%2B

Table 1: Prediction interval accuracy for all Australian age/gender
groups.

![](media/image1.png){width="7.067716535433071in"
height="7.013888888888889in"}

Figure 1: Weekly prediction intervals for Australian females aged 65-74.

Another way to check the validity of the model is to look at the length
of the prediction intervals. The intervals should be long enough to
capture the true values most of the time, but intervals too long leave
too much uncertainty to be worthwhile. Table 2 shows the lengths of the
prediction intervals for the spline, ETS, and weekly average. The spline
intervals tend to be nearly the same length as those of the ETS for ages
0 - 74 (the weekly average has a short length but is woefully
inaccurate). It is in ages 75%2B (and when aggregating across all age
groups) that the spline intervals are longer than its counterparts. The
significant increase in the uncertainty surrounding the older age
categories is something that will be looked into.

%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > **Country /  | > **Average    | > **ETS (PI    | > **spline (PI |
| > Age group**  | > (PI          | > length)**    | > length)**    |
|                | > length)**    |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Female  | > 8.9          | > 20           | > 20           |
| > 0-44         |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Female  | > 18.6         | > 43           | > 43           |
| > 45-64        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Female  | > 24.9         | > 52           | > 53           |
| > 65-74        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Female  | > 37.8         | > 70           | > 78           |
| > 75-84        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Female  | > 70.3         | > 103          | > 148          |
| > 85 and over  |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Female  | > 106.5        | > 143          | > 225          |
| > Total        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Male    | > 10.0         | > 21           | > 21           |
| > 0-44         |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Male    | > 23.6         | > 50           | > 53           |
| > 45-64        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Male    | > 36.0         | > 63           | > 72           |
| > 65-74        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Male    | > 45.1         | > 78           | > 93           |
| > 75-84        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Male 85 | > 60.2         | > 87           | > 118          |
| > and over     |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Male    | > 107.2        | > 143          | > 210          |
| > Total        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Total   | > 13.8         | > 29           | > 29           |
| > 0-44         |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Total   | > 28.3         | > 66           | > 66           |
| > 45-64        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Total   | > 50.8         | > 81           | > 98           |
| > 65-74        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Total   | > 64.7         | > 105          | > 130          |
| > 75-84        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Total   | > 111.9        | > 135          | > 228          |
| > 85 and over  |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > AUS: Total   | > 191.0        | > 202          | > 386          |
| > Total        |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > median       | > 41.5         | > 74           | > 85           |
| > length       |                |                |                |
%2B----------------%2B----------------%2B----------------%2B----------------%2B
| > mean length  | > 56.1         | > 83           | > 115          |
%2B----------------%2B----------------%2B----------------%2B----------------%2B

Table 2: Prediction interval length for all Australian age/gender
groups.

**References**

***Splines in Statistics*** (article)\
**Author**

> Edward J. Wegman and Ian W. Wright

**Journal**

> Journal of the American Statistical Association

**Year**

> 1983

**Volume**

> 78

**Number**

> 382

**Pages**

> 351\--365

**Issn**

> 01621459

**Publisher**

> \[American Statistical Association, Taylor & Francis, Ltd.\]

**Url**

> http://www.jstor.org/stable/2288640

***Stable and efficient multiple smoothing parameter estimation for
generalized additive models*** (article)\
**Author**

> S. N. Wood

**Journal**

> Journal of the American Statistical Association

**Year**

> 2004

**Volume**

> 99

**Number**

> 467

**Pages**

> 673-686

***Generalized Additive Models: An Introduction with R*** (book)\
**Publisher**

> Chapman and Hall/CRC

**Year**

> 2017

**Author**

> S.N Wood

**Edition**

> 2