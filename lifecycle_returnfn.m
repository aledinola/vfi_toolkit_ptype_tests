function F = lifecycle_returnfn(aprime,a,y,theta,sigma,r,w,ej)
% LIFECYCLE_RETURNFN Evaluate lifecycle CRRA utility for one choice.
%
% INPUTS:
% aprime: scalar next-period assets
% a:      scalar current assets
% y:      scalar productivity shock
% theta:  scalar permanent type
% sigma:  scalar risk aversion parameter
% r:      scalar interest rate
% w:      scalar wage
% ej:     scalar age-efficiency profile value
%
% OUTPUTS:
% F:      scalar utility value, or -Inf if consumption is non-positive

c = (1+r)*a + w*theta*y*ej - aprime;

F = -Inf;

if c > 0
    if abs(sigma-1) < 1e-12
        F = log(c);
    else
        F = (c^(1-sigma)-1)/(1-sigma);
    end
end

end %end function
