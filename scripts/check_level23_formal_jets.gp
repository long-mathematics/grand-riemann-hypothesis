\\ Exact Taylor series over the cubic CM j-field and its quadratic resolvent.
\\ Run with: gp -fq scripts/check_level23_formal_jets.gp
H = polclass(-23, 0, y);
j = Mod(y, H);
q = j / (j - 1728);
A = -3*q;
B = -2*q;
b = -432*q;  \\ sixth invariant derivative of u=1/x at the origin
t = x + O(x^73);
ell = intformal(1 / sqrt(1 + A*t^4 + B*t^6));
U = subst(serreverse(ell), x, b*ell);

P = y^2-y+6;
w = Mod(y, P);
elliptic = vector(72, k, lift(polcoef(U, k)));
quadratic = vector(72, k, lift(binomial(w, k)));

\\ All primes tested have unramified power bases. Once p clears all
\\ denominators, dimension of the residual ideal is the denominator exponent.
den_index(vals, poly, p, m) = {
    my(divisor = Mod(1,p)*poly, entry);
    for (k=1, m,
        entry = p*vals[k];
        if (valuation(denominator(entry), p) > 0, error("Higher denominator"));
        divisor = gcd(divisor, Mod(1,p)*entry);
    );
    poldegree(poly) - poldegree(divisor);
};

run_checks() = {
    my(primes = [41,43,59], expected = [[3,0],[0,2],[0,0]]);
    if (polcoef(U, 1) != b || subst(ell, x, U) != b*ell,
        error("Formal composition failed"));
    if (factor(abs(6*poldisc(H)*subst(H,y,0)*subst(H,y,1728)))[,1]~ != [2,3,5,7,11,17,19,23],
        error("Bad-prime list mismatch"));
    for (i=1, #primes,
        my(p=primes[i], h, obstruction, e, z);
        if (poldisc(H)%p == 0, error("Bad power basis"));
        h = polcoef(1 / sqrt(1 + A*t^4 + B*t^6), p-1);
        obstruction = (h*(b-b^p) - p*polcoef(U,p));
        if (Mod(1,p)*lift(obstruction) != 0, error("Residue formula failed"));
        if (den_index(elliptic,H,p,36) || den_index(quadratic,P,p,36),
            error("Unexpected early denominator"));
        e = den_index(elliptic,H,p,72);
        z = den_index(quadratic,P,p,72);
        if ([e,z] != expected[i], error("Local index mismatch"));
        print("p=",p,"  elliptic=",e,"  quadratic=",z,"  total=",e+z);
    );
};
multi_carry() = {
    my(p=13);
    if (poldegree(factormod(H,p)[1,1]) != 3, error("Unexpected Frobenius"));
    for (k=0,72,
        if (valuation(denominator(lift(polcoef(U,k))*k!),p) > 0,
            error("Hurwitz coefficient is nonintegral"));
    );
    for (i=1,2,
        my(m=36*i, a=m\p, witness=lift(polcoef(U^a,a*p))*p^a);
        if (valuation(denominator(witness),p)>0 || Mod(1,p)*witness == 0,
            error("Power witness failed"));
        print("p=13  m=",m,"  power=",a,"  cubic denominator norm exponent=",3*a);
    );
};
iferr(run_checks(); multi_carry(), err, print(err); quit(1));
