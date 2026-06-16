function [G] = unitSquareGL(N)
    [pts, wts] = legpts(N);

    pts = pts';

    x = 0.5.*pts + 0.5;

    G.N = 4*N;

    % G.r = r;

    panel1.x = 0.5 + zeros(1,N);
    panel1.y = 0.5 - x;
    panel1.px = zeros(1,N);
    panel1.py = -1 + zeros(1,N);
    panel1.ppx = zeros(1,N);
    panel1.ppy = zeros(1,N);

    panel1.w = wts .* sqrt(panel1.px.^2 + panel1.py.^2);

    panel2.x = 0.5 - x;
    panel2.y = -0.5 + zeros(1,N);
    panel2.px = -1 + zeros(1,N);
    panel2.py = zeros(1,N);
    panel2.ppx = zeros(1,N);
    panel2.ppy = zeros(1,N);

    panel2.w = wts .* sqrt(panel2.px.^2 + panel2.py.^2);

    panel3.x = -0.5 + zeros(1,N);
    panel3.y = -0.5+x;
    panel3.px = zeros(1,N);
    panel3.py = ones(1,N);
    panel3.ppx = zeros(1,N);
    panel3.ppy = zeros(1,N);

    panel3.w = wts .* sqrt(panel3.px.^2 + panel3.py.^2);

    panel4.x = -0.5 + x;
    panel4.y = 0.5 + zeros(1,N);
    panel4.px = ones(1,N);
    panel4.py = zeros(1,N);
    panel4.ppx = zeros(1,N);
    panel4.ppy = zeros(1,N);

    panel4.w = wts .* sqrt(panel4.px.^2 + panel4.py.^2);

    % G.panels = [panel1, panel2, panel3, panel4];

    G.x = [panel1.x, panel2.x, panel3.x, panel4.x];
    G.y = [panel1.y, panel2.y, panel3.y, panel4.y];

    G.px = [panel1.px, panel2.px, panel3.px, panel4.px];
    G.py = [panel1.py, panel2.py, panel3.py, panel4.py];

    G.ppx = [panel1.ppx, panel2.ppx, panel3.ppx, panel4.ppx];
    G.ppy = [panel1.ppy, panel2.ppy, panel3.ppy, panel4.ppy];

    G.nx = G.py;
    G.ny = -G.px;

    G.n = [G.nx ; G.ny];

    for i = 1:G.N
        G.n(:,i) = G.n(:,i) / norm(G.n(:,i));
    end

    G.w = 0.5 .* [panel1.w, panel2.w, panel3.w, panel4.w];

    G.z = G.x + 1i.*G.y;
    G.zp = G.px + 1i*G.py;

    G.sp = abs(G.zp);

    G.nz = -1i*G.zp./G.sp;
end
