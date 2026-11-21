% Unterroutine zur Quadratur
% Hier wird von einem quadratischen Rechengebiet ausgegangen
% -------------------------------------------------------------------------------------------------

function int = quadratur_vergleichsloesung(N, hx, hy, rho, G)

  % Vorbereitungen
  n = N+1;
  int = zeros(n^2,1);

  % Integration für jeden Knoten (x_coord,y_coord)
  for j = 1:n
    y_coord = (j-1)*hy;                                                         % y-Koordinate des Knotens
    for i = 1:n
      x_coord = (i-1)*hx;                                                       % x-Koordinate des Knotens
      num_knoten = (j-1)*n + i;                                                 % globale Knotennummer

      % Aufteilen des Integrals in N^2 Teilintegrale mit konstanter Dichte
      for k = 1:N
        for l = 1:N
          num_elem = (k-1)*N + l;                                               % globale Elementnummer
          x_0 = (l-1)*hx; y_0 = (k-1)*hy;                                       % linker Intervallrand für x und y
          x_1 = x_0 + hx; y_1 = y_0 + hy;                                       % rechter Intervallrand für x und y
          I_m = gaussquadratur(x_0,x_1,y_0,y_1,x_coord,y_coord);                % m. Teilintegral
          int(num_knoten) += rho(num_elem) * I_m;
        endfor
      endfor

    endfor
  endfor

  % Gravitationskonstante dranmultiplizieren
  int *= G;

endfunction
