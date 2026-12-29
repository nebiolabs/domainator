    // A stand-in for a canvas 2D context that records what is drawn on it as SVG, so a view can
    // draw its screen, its PNG export and its SVG export with one function. It covers the part of
    // the canvas API those drawings use: paths of lines, rectangles, circles and arcs, filled or
    // stroked; rectangles; text; translate, scale, rotate, save and restore; dashes and
    // globalAlpha. A rotated drawing may only be scaled by the same factor on both axes.
    // Clipping is ignored, so a drawing must keep to its area itself.
    function createSvgContext(width, height) {
        const parts = [];
        let path = [];
        const stack = [];
        const transform = {tx: 0, ty: 0, sx: 1, sy: 1, angle: 0};
        // A real context measures text, so labels are laid out as they are on the screen.
        const measurer = document.createElement('canvas').getContext('2d');
        const round = value => Math.round(value * 100) / 100;
        const exactX = (x, y) => transform.tx + (transform.angle === 0 ? x * transform.sx
            : Math.cos(transform.angle) * x * transform.sx - Math.sin(transform.angle) * y * transform.sy);
        const exactY = (x, y) => transform.ty + (transform.angle === 0 ? y * transform.sy
            : Math.sin(transform.angle) * x * transform.sx + Math.cos(transform.angle) * y * transform.sy);
        const X = (x, y) => round(exactX(x, y));
        const Y = (x, y) => round(exactY(x, y));
        const P = (x, y) => X(x, y) + ' ' + Y(x, y);
        const W = w => round(w * transform.sx);
        const H = h => round(h * transform.sy);

        function paint(style, kind) {
            const {color, opacity} = svgColorParts(style);
            const alpha = opacity * ctx.globalAlpha;
            return kind + '="' + escapeXml(color) + '"' + (alpha < 1 ? ' ' + kind + '-opacity="' + round(alpha) + '"' : '');
        }

        function strokeAttributes() {
            let attributes = paint(ctx.strokeStyle, 'stroke') + ' stroke-width="' + round(ctx.lineWidth * transform.sx) + '"';
            if (ctx.dash.length > 0) {
                attributes += ' stroke-dasharray="' + ctx.dash.map(round).join(' ') + '"';
            }
            return attributes;
        }

        // A rectangle's outline, for when it is rotated and so cannot be a <rect>.
        function rectPath(x, y, w, h) {
            return 'M' + P(x, y) + 'L' + P(x + w, y) + 'L' + P(x + w, y + h) + 'L' + P(x, y + h) + 'Z';
        }

        const ctx = {
            fillStyle: '#000000',
            strokeStyle: '#000000',
            lineWidth: 1,
            font: '10px sans-serif',
            textAlign: 'start',
            textBaseline: 'alphabetic',
            globalAlpha: 1,
            lineCap: 'butt',
            lineJoin: 'miter',
            dash: [],
            save() {
                stack.push({
                    fillStyle: ctx.fillStyle, strokeStyle: ctx.strokeStyle, lineWidth: ctx.lineWidth, font: ctx.font,
                    textAlign: ctx.textAlign, textBaseline: ctx.textBaseline, globalAlpha: ctx.globalAlpha,
                    dash: ctx.dash.slice(), transform: Object.assign({}, transform),
                });
            },
            restore() {
                const saved = stack.pop();
                if (!saved) { return; }
                Object.assign(transform, saved.transform);
                delete saved.transform;
                Object.assign(ctx, saved);
            },
            translate(x, y) {
                [transform.tx, transform.ty] = [exactX(x, y), exactY(x, y)];
            },
            rotate(angle) { transform.angle += angle; },
            scale(x, y) {
                transform.sx *= x;
                transform.sy *= y;
            },
            setTransform() {},
            setLineDash(segments) { ctx.dash = segments.slice(); },
            clip() {},
            clearRect() {},
            beginPath() { path = []; },
            closePath() { path.push('Z'); },
            moveTo(x, y) { path.push('M' + P(x, y)); },
            lineTo(x, y) { path.push('L' + P(x, y)); },
            rect(x, y, w, h) {
                if (transform.angle !== 0) {
                    path.push(rectPath(x, y, w, h));
                    return;
                }
                path.push('M' + P(x, y) + 'h' + W(w) + 'v' + H(h) + 'h' + W(-w) + 'Z');
            },
            arc(x, y, r, start = 0, end = 2 * Math.PI, anticlockwise = false) {
                const radius = W(r);
                const turn = 2 * Math.PI;
                const span = anticlockwise ? start - end : end - start;
                if (span < turn) {
                    // An SVG arc is ambiguous near a half or a whole turn, so a wide one is two.
                    const sweep = (((span % turn) + turn) % turn) * (anticlockwise ? -1 : 1);
                    const at = angle => P(x + r * Math.cos(angle), y + r * Math.sin(angle));
                    const pieces = Math.abs(sweep) > Math.PI / 2 ? 4 : 1;
                    path.push((path.length > 0 ? 'L' : 'M') + at(start));
                    for (let i = 1; i <= pieces; i++) {
                        path.push('A' + radius + ' ' + radius + ' 0 0 ' + (anticlockwise ? 0 : 1) + ' ' +
                            at(start + sweep * i / pieces));
                    }
                    return;
                }
                // The two directions differ, so that a circle can be a hole in another.
                const flags = ' 0 1 ' + (anticlockwise ? 1 : 0) + ' ';
                path.push('M' + round(X(x, y) - radius) + ' ' + Y(x, y) +
                    'a' + radius + ' ' + radius + flags + round(2 * radius) + ' 0' +
                    'a' + radius + ' ' + radius + flags + round(-2 * radius) + ' 0');
            },
            fill() {
                if (path.length > 0) {
                    parts.push('<path d="' + path.join('') + '" ' + paint(ctx.fillStyle, 'fill') + '/>');
                }
            },
            stroke() {
                if (path.length > 0) {
                    parts.push('<path d="' + path.join('') + '" fill="none" ' + strokeAttributes() + '/>');
                }
            },
            fillRect(x, y, w, h) {
                if (transform.angle !== 0) {
                    parts.push('<path d="' + rectPath(x, y, w, h) + '" ' + paint(ctx.fillStyle, 'fill') + '/>');
                    return;
                }
                parts.push('<rect x="' + X(x, y) + '" y="' + Y(x, y) + '" width="' + W(w) + '" height="' + H(h) + '" ' +
                    paint(ctx.fillStyle, 'fill') + '/>');
            },
            strokeRect(x, y, w, h) {
                if (transform.angle !== 0) {
                    parts.push('<path d="' + rectPath(x, y, w, h) + '" fill="none" ' + strokeAttributes() + '/>');
                    return;
                }
                parts.push('<rect x="' + X(x, y) + '" y="' + Y(x, y) + '" width="' + W(w) + '" height="' + H(h) + '" fill="none" ' +
                    strokeAttributes() + '/>');
            },
            measureText(text) {
                measurer.font = ctx.font;
                return measurer.measureText(text);
            },
            fillText(text, x, y) {
                const anchor = {center: 'middle', right: 'end', end: 'end'}[ctx.textAlign] || 'start';
                const baseline = {middle: 'central', top: 'hanging', hanging: 'hanging', bottom: 'text-after-edge'}[ctx.textBaseline];
                const turned = transform.angle === 0 ? '' : ' transform="rotate(' +
                    round(transform.angle * 180 / Math.PI) + ' ' + P(x, y) + ')"';
                parts.push('<text x="' + X(x, y) + '" y="' + Y(x, y) + '"' + turned + ' style="font: ' + escapeXml(ctx.font) + '" ' +
                    paint(ctx.fillStyle, 'fill') + (anchor !== 'start' ? ' text-anchor="' + anchor + '"' : '') +
                    (baseline ? ' dominant-baseline="' + baseline + '"' : '') + '>' + escapeXml(String(text)) + '</text>');
            },
            toSVG() {
                return '<svg xmlns="http://www.w3.org/2000/svg" width="' + width + '" height="' + height +
                    '" viewBox="0 0 ' + width + ' ' + height + '">' + parts.join('') + '</svg>';
            },
        };
        return ctx;
    }
