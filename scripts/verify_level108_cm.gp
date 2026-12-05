\\ Exact arithmetic for verify_level108_cm.py. Standard output consists of
\\ nine JSON arrays, each recording a symplectic basis of a polarized ideal.

check(ok, message) = if(!ok, error(message));

\\ For a unimodular alternating integral form E, split off a hyperbolic
\\ plane <a,b> with E(a,b)=1 and recurse on its integral orthogonal.
symplectic_basis(form) = {
  my(size = matsize(form)[1], genus = size \ 2);
  my(a = matid(size)[,1], b = matsolvemod(Mat(a~ * form), 0, 1));
  if(genus == 1, return(matconcat([a, b])));
  my(orthogonal = matkerint(matconcat([a~ * form; b~ * form])));
  my(rest = orthogonal * symplectic_basis(orthogonal~ * form * orthogonal));
  my(left = vecextract(rest, "..", Str("1..", genus-1)));
  my(right = vecextract(rest, "..", Str(genus, "..", size-2)));
  return(matconcat([a, left, b, right]));
}

emit_basis(nf, conjugation, coordinates, ideal, xi, type_index, class_index) = {
  my(basis = vector(6, i, nfbasistoalg(nf, ideal[,i])));
  my(conjugates = vector(6, i, subst(lift(basis[i]), x, conjugation)));
  my(form = matrix(6, 6, i, j, trace(xi * basis[i] * conjugates[j])));
  check(denominator(form) == 1 && form == -form~ && matdet(form) == 1,
        "Riemann form is not alternating, integral and unimodular");
  my(change = symplectic_basis(form));
  my(zero = matrix(3,3), identity = matid(3));
  my(standard_form = matconcat([zero,identity; -identity,zero]));
  check(denominator(change) == 1 && abs(matdet(change)) == 1 &&
        change~ * form * change == standard_form, "invalid symplectic basis");
  my(power_basis = matrix(6, 6, i, j, polcoef(lift(basis[j]), i-1)));
  my(result = coordinates^-1 * power_basis * change, den = denominator(result));
  print([type_index, class_index, den, vector(6, i, Vec(den * result[i,]))]);
}

main() = {
  my(cubic = x^3 - 24*x - 42, real_field = bnfinit(cubic, 1));
  check(bnfcertify(real_field) && real_field.disc == 7668 &&
        bnfnarrow(real_field)[1] == 1, "real cubic narrow class number");
  my(composite = polcompositum(cubic, x^2+3, 1)[1]);
  my(field = bnfinit(composite[1], 1), nf = field.nf);
  my(t = composite[2], w = composite[3], slope = composite[4]);
  my(conjugation = -w + slope*t);  \\ The primitive element is w + slope*t.
  check(bnfcertify(field) && field.cyc == [3] && nf.disc == -176394672,
        "sextic field discriminant or certified class group");
  check(subst(lift(t), x, conjugation) == t &&
        subst(lift(w), x, conjugation) == -w, "complex conjugation");

  my(bad_primes = [2,3]);
  for(k=1, #bad_primes,
    my(places = idealprimedec(nf, bad_primes[k]));
    check(#places == 1 && nfislocalpower(nf, places[1], 2, 3),
          "2 is not a local cube at a prime above 2 or 3"));
  my(places = idealprimedec(nf, 7));
  my(selected = select(P -> idealval(nf, t, P)>0 && idealval(nf, w-2, P)>0, places));
  check(#selected == 1, "could not identify (7,t,w-2)");
  my(P = selected[1], Pbar = nfgaloisapply(nf, conjugation, P));
  check(idealnorm(nf, P) == 7 && !nfislocalpower(nf, P, 2, 3),
        "the norm-seven prime must have nontrivial cubic Frobenius");
  my(order_ideal = matid(6), J = idealdiv(nf, Pbar, P), Jbar = idealdiv(nf, P, Pbar));
  my(ideals = [order_ideal, J, Jbar]);
  check(idealmul(nf, J, Jbar) == order_ideal &&
        idealhnf(nf, nfgaloisapply(nf, conjugation, J)) == Jbar,
        "conjugate inverse ideals");
  my(classes = vector(3, i, bnfisprincipal(field, ideals[i], 0)[1] % 3));
  check(#Set(classes) == 3, "the ideals must represent all three classes");

  my(different = (t^2 - 6*t - 6)*w);
  check(idealhnf(nf, different) == idealhnf(nf, nf.diff),
        "the proposed generator does not generate the different");
  my(u = 5*t^2 - 17*t - 61, v = 4*t^2 - 13*t - 53);
  my(twists = [-u, v, 1]);
  my(coordinates = matrix(6, 6, i, j,
        polcoef(lift(t^((j-1)%3) * w^((j-1)\3)), i-1)));
  for(type_index=1, 3,
    my(xi = -twists[type_index]/different);
    check(idealhnf(nf, xi*different) == order_ideal, "polarization twist must be a unit");
    for(class_index=0, 2,
      emit_basis(nf, conjugation, coordinates, ideals[class_index+1],
                 xi, type_index, class_index)));
}

iferr(main(), failure, print("PARI verification failed: ", failure); quit(1));
