% Die Matrix B realisiert das Assemblieren des Dichte-Teils der rechten Seite, dazu
% f_rand_temp speichert die Beiträge des Randterms auf der rechten Seite für jeden Knoten
% -------------------------------------------------------------------------------------------------

function [B_temp, f_rand_temp] = Vorwaertsoperator(b,g,E,aktive_zellen,aktive_knoten,n_zellen,n_knoten)

  % Vorbereitungen
  B_temp = zeros(n_knoten,n_zellen);
  f_rand_temp = zeros(n_knoten,1);

  % Iteration über alle aktiven Zellen
  for k = 1:n_zellen

    % Knotennummern unter den aktiven Knoten
    i = aktive_zellen(k,1); j = aktive_zellen(k,2);
    [lu ru ro lo] = knotennummern_einer_zelle(i,j,aktive_knoten);
    globale_dofs = [lu ru ro lo];

    % Aufbau B und f_rand
    B_temp(globale_dofs,k) = b;                                                 % Konstruktion erlaubt B*roh=f_dichte für den ersten Anteil
    g_lokal = g(globale_dofs);                                                  % Raussuchen der Werte von g an den Ecken des Elements
    f_rand_temp(globale_dofs) += E*g_lokal;                                     % Randanteil in schwacher Form

  endfor

endfunction
