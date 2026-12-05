"""Shared shape paths for native pathway PTM bodies and segments."""

PTM_SHAPE_JS = r"""
const mkPtmGeometry = Object.freeze({
    renderShape(nativeShape, wide) {
        if (!wide) return nativeShape;
        if (nativeShape === 'square') return 'rectangle';
        if (nativeShape === 'diamond') return 'hexagon';
        return 'pill';
    },
    diamond(x, y, halfWidth, halfHeight) {
        return [[x,y-halfHeight],[x+halfWidth,y],[x,y+halfHeight],[x-halfWidth,y]];
    },
    polygon(spec) {
        const {renderShape, centerX, centerY, width, height, left, top} = spec;
        if (renderShape === 'diamond') return this.diamond(centerX, centerY, width / 2, height / 2);
        const right = left + width;
        const bottom = top + height;
        if (renderShape === 'hexagon') {
            const tipWidth = height / 2;
            return [[left, centerY], [left + tipWidth, top], [right - tipWidth, top],
                    [right, centerY], [right - tipWidth, bottom], [left + tipWidth, bottom]];
        }
        if (renderShape === 'rectangle') return [[left, top], [right, top], [right, bottom], [left, bottom]];
        return null;
    },
    circleSlice(x,y,r,left,right,boundaryOnly=false) {
        left=Math.max(x-r,Math.min(x+r,left)); right=Math.max(left,Math.min(x+r,right));
        const a=Math.sqrt(Math.max(0,r*r-(left-x)**2)),b=Math.sqrt(Math.max(0,r*r-(right-x)**2));
        return `M ${left} ${y-a} A ${r} ${r} 0 0 1 ${right} ${y-b} ` +
               (boundaryOnly ? `M ${right} ${y+b} ` : `L ${right} ${y+b} `) +
               `A ${r} ${r} 0 0 1 ${left} ${y+a}` + (boundaryOnly ? '' : ' Z');
    },
    slicePolygon(points, left, right) {
        let output = points;
        for (const [edge, sign] of [[left,1],[right,-1]]) {
            const input = output;
            output = [];
            for (let i=0; i<input.length; i++) {
                const a=input[i], b=input[(i+1)%input.length];
                const insideA=sign*(a[0]-edge)>=-1e-9, insideB=sign*(b[0]-edge)>=-1e-9;
                if (insideA) output.push(a);
                if (insideA !== insideB) {
                    const t=(edge-a[0])/(b[0]-a[0]);
                    output.push([edge,a[1]+t*(b[1]-a[1])]);
                }
            }
        }
        return output;
    },
    sliceBoundary(points, left, right) {
        const paths=[];
        for (let i=0;i<points.length;i++) {
            const a=points[i], b=points[(i+1)%points.length], dx=b[0]-a[0];
            let start=0,end=1;
            if (Math.abs(dx)<1e-9) {
                if (a[0]<left || a[0]>right) continue;
            } else {
                const t1=(left-a[0])/dx,t2=(right-a[0])/dx;
                start=Math.max(0,Math.min(t1,t2)); end=Math.min(1,Math.max(t1,t2));
            }
            if (end-start<=1e-9) continue;
            paths.push(`M ${a[0]+start*dx} ${a[1]+start*(b[1]-a[1])} L ${a[0]+end*dx} ${a[1]+end*(b[1]-a[1])}`);
        }
        return paths.join(' ');
    }
});
"""
