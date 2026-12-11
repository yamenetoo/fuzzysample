"""Bibliography of fuzzysample.

Docstrings cite works by key in square brackets, e.g. ``[HesamianAkbari2018]``.
``fuzzysample.references.cite(key)`` returns the full reference;
``cite()`` returns the citation of the package itself, and ``BIBTEX`` holds
its BibTeX entry.
"""
from __future__ import annotations

REFERENCES = {
    # --- fuzzy sets, fuzzy numbers, extension principle ------------------------
    "Zadeh1965": "Zadeh, L. A. (1965). Fuzzy sets. Information and Control, 8(3), 338-353.",
    "Zadeh1975": ("Zadeh, L. A. (1975). The concept of a linguistic variable and its application "
                  "to approximate reasoning - I. Information Sciences, 8(3), 199-249."),
    "Nguyen1978": ("Nguyen, H. T. (1978). A note on the extension principle for fuzzy sets. "
                   "Journal of Mathematical Analysis and Applications, 64(2), 369-380."),
    "DuboisPrade1978": ("Dubois, D., & Prade, H. (1978). Operations on fuzzy numbers. "
                        "International Journal of Systems Science, 9(6), 613-626."),
    "DuboisPrade1987": ("Dubois, D., & Prade, H. (1987). The mean value of a fuzzy number. "
                        "Fuzzy Sets and Systems, 24(3), 279-300."),
    "Heilpern1992": ("Heilpern, S. (1992). The expected value of a fuzzy number. "
                     "Fuzzy Sets and Systems, 47(1), 81-86."),
    "DelgadoVilaVoxman1998": ("Delgado, M., Vila, M. A., & Voxman, W. (1998). On a canonical "
                              "representation of fuzzy numbers. Fuzzy Sets and Systems, 93(1), 125-135."),
    "Coroianu2013": ("Coroianu, L., Gagolewski, M., & Grzegorzewski, P. (2013). Nearest piecewise "
                     "linear approximation of fuzzy numbers. Fuzzy Sets and Systems, 233, 26-51."),
    "Hukuhara1967": ("Hukuhara, M. (1967). Integration des applications mesurables dont la valeur "
                     "est un compact convexe. Funkcialaj Ekvacioj, 10, 205-223."),
    "Stefanini2010": ("Stefanini, L. (2010). A generalization of Hukuhara difference and division "
                      "for interval and fuzzy arithmetic. Fuzzy Sets and Systems, 161(11), 1564-1584."),
    # --- fuzzy random variables, ontic and epistemic views ---------------------
    "Kwakernaak1978": ("Kwakernaak, H. (1978). Fuzzy random variables - I. Definitions and "
                       "theorems. Information Sciences, 15(1), 1-29."),
    "PuriRalescu1986": ("Puri, M. L., & Ralescu, D. A. (1986). Fuzzy random variables. "
                        "Journal of Mathematical Analysis and Applications, 114(2), 409-422."),
    "CousoDubois2014": ("Couso, I., & Dubois, D. (2014). Statistical reasoning with set-valued "
                        "information: Ontic vs. epistemic views. International Journal of "
                        "Approximate Reasoning, 55(7), 1502-1518."),
    # --- metrics and distances -------------------------------------------------
    "DiamondKloeden1990": ("Diamond, P., & Kloeden, P. (1990). Metric spaces of fuzzy sets. "
                           "Fuzzy Sets and Systems, 35(2), 241-249."),
    "Bertoluzza1995": ("Bertoluzza, C., Corral, N., & Salas, A. (1995). On a new class of "
                       "distances between fuzzy numbers. Mathware & Soft Computing, 2(2), 71-84."),
    "Grzegorzewski1998": ("Grzegorzewski, P. (1998). Metrics and orders in space of fuzzy "
                          "numbers. Fuzzy Sets and Systems, 97(1), 83-94."),
    "YaoWu2000": ("Yao, J.-S., & Wu, K. (2000). Ranking fuzzy numbers based on decomposition "
                  "principle and signed distance. Fuzzy Sets and Systems, 116(2), 275-288."),
    "Trutschnig2009": ("Trutschnig, W., Gonzalez-Rodriguez, G., Colubi, A., & Gil, M. A. (2009). "
                       "A new family of metrics for compact, convex (fuzzy) sets based on a "
                       "generalized concept of mid and spread. Information Sciences, 179(23), "
                       "3964-3972."),
    "HesamianAkbari2018": ("Hesamian, G., & Akbari, M. G. (2018). Fuzzy absolute error distance "
                           "measure based on a generalised difference operation. International "
                           "Journal of Systems Science, 49(11), 2454-2462. "
                           "https://doi.org/10.1080/00207721.2018.1505002"),
    "Hesamian2020": ("Hesamian, G. (2020). A fuzzy distance measure for fuzzy numbers. "
                     "Control and Optimization in Applied Mathematics, 5(1)."),
    # --- statistics ------------------------------------------------------------
    "Frechet1948": ("Frechet, M. (1948). Les elements aleatoires de nature quelconque dans un "
                    "espace distancie. Annales de l'Institut Henri Poincare, 10(4), 215-310."),
    "Korner1997": ("Korner, R. (1997). On the variance of fuzzy random variables. "
                   "Fuzzy Sets and Systems, 92(1), 83-93."),
    "Sinova2012": ("Sinova, B., Gil, M. A., Colubi, A., & Van Aelst, S. (2012). The median of a "
                   "random fuzzy number. The 1-norm distance approach. Fuzzy Sets and Systems, "
                   "200, 99-115."),
    "Efron1979": ("Efron, B. (1979). Bootstrap methods: Another look at the jackknife. "
                  "The Annals of Statistics, 7(1), 1-26."),
    "GrzegorzewskiRomaniuk2022": ("Grzegorzewski, P., & Romaniuk, M. (2022). Bootstrap methods "
                                  "for epistemic fuzzy data. International Journal of Applied "
                                  "Mathematics and Computer Science, 32(2), 285-297. "
                                  "https://doi.org/10.34768/amcs-2022-0021"),
    "GrzegorzewskiRomaniuk2024": ("Grzegorzewski, P., & Romaniuk, M. (2024). Bootstrapped tests "
                                  "for epistemic fuzzy data. International Journal of Applied "
                                  "Mathematics and Computer Science, 34(2), 277-289."),
    "Romaniuk2024": ("Romaniuk, M., Grzegorzewski, P., & Parchami, A. (2024). FuzzySimRes: "
                     "Epistemic bootstrap - an efficient tool for statistical inference based on "
                     "imprecise data. The R Journal, 16(1)."),
    "Nelsen2006": "Nelsen, R. B. (2006). An Introduction to Copulas (2nd ed.). Springer.",
    # --- interval-valued fuzzy numbers -----------------------------------------
    "Gorzalczany1987": ("Gorzalczany, M. B. (1987). A method of inference in approximate "
                        "reasoning based on interval-valued fuzzy sets. Fuzzy Sets and Systems, "
                        "21(1), 1-17."),
    "WangLi1998": ("Wang, G., & Li, X. (1998). The applications of interval-valued fuzzy numbers "
                   "and interval-distribution numbers. Fuzzy Sets and Systems, 98(3), 331-335."),
    "Mendel2006": ("Mendel, J. M., John, R. I., & Liu, F. (2006). Interval type-2 fuzzy logic "
                   "systems made simple. IEEE Transactions on Fuzzy Systems, 14(6), 808-821."),
    "Torkian2014": ("Torkian, F., Arefi, M., & Akbari, M. G. (2014). Multivariate least squares "
                    "regression using interval-valued fuzzy data and based on extended Yao-Wu "
                    "signed distance. International Journal of Computational Intelligence "
                    "Systems, 7(1), 172-185."),
    "AkbariHesamian2018": ("Akbari, M. G., & Hesamian, G. (2018). Signed-distance measures "
                           "oriented to rank interval-valued fuzzy numbers. IEEE Transactions on "
                           "Fuzzy Systems, 26(6), 3506-3513."),
    "HesamianAkbari2020": ("Hesamian, G., & Akbari, M. G. (2020). An interval-valued fuzzy "
                           "distance measure between two interval-valued fuzzy numbers. "
                           "Computational and Applied Mathematics, 39(1). "
                           "https://doi.org/10.1007/s40314-019-1005-3"),
    # --- intuitionistic fuzzy numbers -------------------------------------------
    "Atanassov1986": ("Atanassov, K. T. (1986). Intuitionistic fuzzy sets. Fuzzy Sets and Systems, "
                      "20(1), 87-96."),
    "DeschrijverKerre2003": ("Deschrijver, G., & Kerre, E. E. (2003). On the relationship between "
                             "some extensions of fuzzy set theory. Fuzzy Sets and Systems, 133(2), "
                             "227-235."),
    "SzmidtKacprzyk2000": ("Szmidt, E., & Kacprzyk, J. (2000). Distances between intuitionistic fuzzy"
                           " sets. Fuzzy Sets and Systems, 114(3), 505-518."),
    "Grzegorzewski2004": ("Grzegorzewski, P. (2004). Distances between intuitionistic fuzzy sets "
                          "and/or interval-valued fuzzy sets based on the Hausdorff metric. Fuzzy "
                          "Sets and Systems, 148(2), 319-328."),
    "Li2010": ("Li, D.-F. (2010). A ratio ranking method of triangular intuitionistic fuzzy numbers "
               "and its application to MADM problems. Computers & Mathematics with Applications, "
               "60(6), 1557-1570."),
    # --- fuzzy regression ------------------------------------------------------
    "TanakaUejimaAsai1982": ("Tanaka, H., Uejima, S., & Asai, K. (1982). Linear regression analysis with "
                             "fuzzy model. IEEE Transactions on Systems, Man, and Cybernetics, 12(6), "
                             "903-907."),
    "Diamond1988": 'Diamond, P. (1988). Fuzzy least squares. Information Sciences, 46(3), 141-157.',
    "DUrsoGastaldi2000": ("D'Urso, P., & Gastaldi, T. (2000). A least-squares approach to fuzzy linear "
                          "regression analysis. Computational Statistics & Data Analysis, 34(4), 427-440."),
    "KoenkerBassett1978": ("Koenker, R., & Bassett, G. (1978). Regression quantiles. Econometrica, 46(1), "
                           "33-50."),
    # --- ranking fuzzy numbers -------------------------------------------------
    "Yager1981": ("Yager, R. R. (1981). A procedure for ordering fuzzy subsets of the unit interval. "
                  "Information Sciences, 24(2), 143-161."),
    "Chen1985": ("Chen, S.-H. (1985). Ranking fuzzy numbers with maximizing set and minimizing set. Fuzzy "
                 "Sets and Systems, 17(2), 113-129."),
    "DuboisPrade1983": ("Dubois, D., & Prade, H. (1983). Ranking fuzzy numbers in the setting of "
                        "possibility theory. Information Sciences, 30(3), 183-224."),
    "LiouWang1992": ("Liou, T.-S., & Wang, M.-J. J. (1992). Ranking fuzzy numbers with integral value. "
                     "Fuzzy Sets and Systems, 50(3), 247-255."),
    "Cheng1998": ("Cheng, C.-H. (1998). A new approach for ranking fuzzy numbers by distance method. Fuzzy "
                  "Sets and Systems, 95(3), 307-317."),
    "AbbasbandyAsady2006": ("Abbasbandy, S., & Asady, B. (2006). Ranking of fuzzy numbers by sign distance."
                            " Information Sciences, 176(16), 2405-2416."),
    # --- software --------------------------------------------------------------
    "Harris2020": ("Harris, C. R., et al. (2020). Array programming with NumPy. Nature, 585, "
                   "357-362."),
    "Virtanen2020": ("Virtanen, P., et al. (2020). SciPy 1.0: Fundamental algorithms for "
                     "scientific computing in Python. Nature Methods, 17, 261-272."),
}

CITATION = ("AL-Mohamad, M. Y., & Parchami, A. (2026). fuzzysample: Simulation and inference "
            "for random fuzzy numbers from a given probability distribution [Computer software]. "
            "https://github.com/yamenetoo/fuzzysample")

BIBTEX = """@software{almohamad2026fuzzysample,
  author  = {AL-Mohamad, M. Yamen and Parchami, Abbas},
  title   = {fuzzysample: Simulation and inference for random fuzzy numbers
             from a given probability distribution},
  year    = {2026},
  url     = {https://github.com/yamenetoo/fuzzysample}
}"""


def cite(key=None):
    """Full reference for ``key`` (see ``REFERENCES``), or the package citation if None."""
    if key is None:
        return CITATION
    try:
        return REFERENCES[key]
    except KeyError:
        raise KeyError(f"unknown reference {key!r}; see fuzzysample.references.REFERENCES") from None
