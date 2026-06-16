function [G] = qbx_boundary(G, r)
%qbx_domain Add QBX expansion points to a boundary curve G
%
% Parameters:
% G     : boundary curve object
% r     : qbx expansion radius
    G.r = r;

    G.xc = [G.x ; G.y] + G.r .* G.n;
end
