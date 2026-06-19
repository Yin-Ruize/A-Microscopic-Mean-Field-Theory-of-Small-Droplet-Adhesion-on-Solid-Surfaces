function out = clim(varargin)
    if nargin == 0
        out = caxis;
    elseif nargin == 1
        caxis(varargin{1});
    else
        ax = varargin{1};
        val = varargin{2};
        caxis(ax, val);
    end
end
