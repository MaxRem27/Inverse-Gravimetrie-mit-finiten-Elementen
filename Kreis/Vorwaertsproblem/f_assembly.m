% Aufbauen der Rechte Seite, Unterscheiden zwischen beiden Termen
% -------------------------------------------------------------------------------------------------

function [f_temp,g_temp] = f_assembly(N,G,h,aktive_knoten,n_knoten,aktive_zellen,n_zellen,rho,randknoten,dirichlet,E)

  %Vorbereitungen
  n = N+1;
  f_temp = zeros(n_knoten,1);                                                   % Lastvektor
  g_temp = zeros(n_knoten,1);                                                   % Werte der Hilfsfunktion g (Homogenisierung)

  % Anteil durch Dichte rho
  b = pi*G*h^2 * ones(4,1);                                                     % lokaler Beitrag durch Dichte

  % Iteration über jede Zelle, Verteilen der lokalen Last auf die lokalen Knoten
  for k = 1:n_zellen

    if rho(k) > 0
      i = aktive_zellen(k,1); j = aktive_zellen(k,2);
      [lu ru ro lo] = knotennummern_einer_zelle(i,j,aktive_knoten);             % Knotennummern unter aktiven Knoten
      f_temp([lu ru ro lo]) += rho(k) * b;                                      % oben fehlte noch rho, pro Element konstant
    endif

  endfor

  % -----------------------------------------------------------------------------------------------

  % Teil durch Randfunktion g
  g_temp(randknoten(:,3)) = dirichlet;                                          % im Inneren 0, am Rand gleich Randwerte

  % Iteration über jede Zelle
  for k = 1:n_zellen

    i = aktive_zellen(k,1); j = aktive_zellen(k,2);
    [lu ru ro lo] = knotennummern_einer_zelle(i,j,aktive_knoten);               % Knotennummern unter aktiven Knoten
    g_lokal = g_temp([lu ru ro lo]);                                            % Raussuchen der Werte von g an den Ecken des Elements
    f_temp([lu ru ro lo]) -= E*g_lokal;                                         % inhomogener Teil in schwacher Form

  endfor

endfunction
