function tf = fg_isFA(P)
% FG_ISFA  true for the finite-activity process (OU-NTS with alpha<0), BM p.21 Lemma D.4.
tf = (strcmp(P.model,'OUNTS') && P.alpha < 0) || ...
     (strcmp(P.model, 'NTSOU') && P.alpha == 0); %% the project itself does not require the case alpha = 0 with NTSOU but from a theoretical completeness it is better to highlight the possibility of this case.
end
