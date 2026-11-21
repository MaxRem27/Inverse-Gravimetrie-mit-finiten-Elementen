% Zusammensetzen des Vorwärtsoperators und Berechnung des Gravitationspotentials
% -------------------------------------------------------------------------------------------------

function [F_temp, V_dichte_temp, V_rand_temp] = V_assembly(A,B,f_rand,randknoten,g,rho)

  F_temp = A\B;                                                                 % numerisch stabiler und effizienter als inv(A)*B
  f_rand(randknoten(:,3)) = 0;                                                  % Wir lösen das homogene Dirichletproblem, daher Nullränder
  V_rand_temp = g-A\f_rand;                                                     % siehe schwache Form
  V_dichte_temp = F_temp*rho;                                                   % nur dieser Teil für Thikonov wichtig

endfunction



