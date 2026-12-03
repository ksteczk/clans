package clans.gui;

import java.awt.BasicStroke;
import java.awt.Color;
import java.awt.Component;
import java.awt.Graphics;
import java.awt.Graphics2D;
import java.awt.RenderingHints;
import java.awt.geom.Arc2D;
import java.awt.geom.Ellipse2D;
import java.awt.geom.Line2D;
import java.awt.geom.Path2D;
import java.awt.geom.Rectangle2D;
import java.awt.geom.RoundRectangle2D;

import javax.swing.Icon;
import javax.swing.UIManager;

/**
 * Crisp Java 8-compatible vector icons in the Feather stroke style.
 * Dynamically resolves {@code Label.foreground} at paint time when {@code fixedColor == null}
 * so icons adapt seamlessly across Light/Dark theme switches.
 */
public final class StudioIcons {

    public enum Kind {
        PLAY,
        STOP,
        ROTATE_CCW,
        MOUSE_POINTER,
        HAND,
        ZOOM_IN,
        SUN,
        MOON,
        CPU,
        ZAP,
        CHECK,
        SLIDERS
    }

    private StudioIcons() {
    }

    public static Icon of(Kind kind, int size) {
        return new VectorIcon(kind, size, null);
    }

    public static Icon of(Kind kind, int size, Color fixedColor) {
        return new VectorIcon(kind, size, fixedColor);
    }

    private static final class VectorIcon implements Icon {
        private final Kind kind;
        private final int size;
        private final Color fixedColor;

        VectorIcon(Kind kind, int size, Color fixedColor) {
            this.kind = kind;
            this.size = Math.max(8, size);
            this.fixedColor = fixedColor;
        }

        @Override
        public int getIconWidth() {
            return size;
        }

        @Override
        public int getIconHeight() {
            return size;
        }

        @Override
        public void paintIcon(Component c, Graphics g, int x, int y) {
            Graphics2D g2 = (Graphics2D) g.create();
            try {
                g2.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
                g2.setRenderingHint(RenderingHints.KEY_STROKE_CONTROL, RenderingHints.VALUE_STROKE_PURE);
                Color color = resolveColor(c);
                g2.setColor(color);
                g2.translate(x, y);
                double s = size / 24.0;
                g2.scale(s, s);
                g2.setStroke(new BasicStroke(2.0f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
                paintKind(g2);
            } finally {
                g2.dispose();
            }
        }

        private Color resolveColor(Component c) {
            if (fixedColor != null) {
                return fixedColor;
            }
            if (c != null && !c.isEnabled()) {
                Color disabled = UIManager.getColor("Button.disabledText");
                if (disabled != null) {
                    return disabled;
                }
            }
            Color fg = UIManager.getColor("Label.foreground");
            return fg != null ? fg : Color.DARK_GRAY;
        }

        private void paintKind(Graphics2D g2) {
            switch (kind) {
                case PLAY: {
                    Path2D tri = new Path2D.Double();
                    tri.moveTo(6.0, 4.0);
                    tri.lineTo(19.5, 12.0);
                    tri.lineTo(6.0, 20.0);
                    tri.closePath();
                    g2.fill(tri);
                    break;
                }
                case STOP: {
                    g2.fill(new RoundRectangle2D.Double(5.5, 5.5, 13.0, 13.0, 2.5, 2.5));
                    break;
                }
                case ROTATE_CCW: {
                    g2.draw(new Arc2D.Double(4.0, 4.0, 16.0, 16.0, 135.0, -295.0, Arc2D.OPEN));
                    Path2D head = new Path2D.Double();
                    head.moveTo(4.0, 4.0);
                    head.lineTo(4.0, 9.5);
                    head.lineTo(9.5, 9.5);
                    g2.draw(head);
                    break;
                }
                case MOUSE_POINTER: {
                    Path2D ptr = new Path2D.Double();
                    ptr.moveTo(5.0, 4.0);
                    ptr.lineTo(11.0, 19.5);
                    ptr.lineTo(13.5, 13.5);
                    ptr.lineTo(19.5, 11.0);
                    ptr.closePath();
                    g2.draw(ptr);
                    g2.draw(new Line2D.Double(13.8, 13.8, 19.0, 19.0));
                    break;
                }
                case HAND: {
                    Path2D hand = new Path2D.Double();
                    // Stylized 4-direction move/hand indicator
                    g2.draw(new Line2D.Double(12.0, 3.0, 12.0, 21.0));
                    g2.draw(new Line2D.Double(3.0, 12.0, 21.0, 12.0));
                    hand.moveTo(9.0, 6.0);
                    hand.lineTo(12.0, 3.0);
                    hand.lineTo(15.0, 6.0);
                    hand.moveTo(9.0, 18.0);
                    hand.lineTo(12.0, 21.0);
                    hand.lineTo(15.0, 18.0);
                    hand.moveTo(6.0, 9.0);
                    hand.lineTo(3.0, 12.0);
                    hand.lineTo(6.0, 15.0);
                    hand.moveTo(18.0, 9.0);
                    hand.lineTo(21.0, 12.0);
                    hand.lineTo(18.0, 15.0);
                    g2.draw(hand);
                    break;
                }
                case ZOOM_IN: {
                    g2.draw(new Ellipse2D.Double(3.5, 3.5, 13.5, 13.5));
                    g2.draw(new Line2D.Double(15.0, 15.0, 20.5, 20.5));
                    g2.draw(new Line2D.Double(10.25, 7.5, 10.25, 13.0));
                    g2.draw(new Line2D.Double(7.5, 10.25, 13.0, 10.25));
                    break;
                }
                case SUN: {
                    g2.draw(new Ellipse2D.Double(7.5, 7.5, 9.0, 9.0));
                    double[][] rays = {
                        {12, 2, 12, 4.5}, {12, 19.5, 12, 22},
                        {2, 12, 4.5, 12}, {19.5, 12, 22, 12},
                        {4.9, 4.9, 6.7, 6.7}, {17.3, 17.3, 19.1, 19.1},
                        {4.9, 19.1, 6.7, 17.3}, {17.3, 6.7, 19.1, 4.9}
                    };
                    for (double[] r : rays) {
                        g2.draw(new Line2D.Double(r[0], r[1], r[2], r[3]));
                    }
                    break;
                }
                case MOON: {
                    Path2D moon = new Path2D.Double();
                    moon.moveTo(19.5, 14.5);
                    moon.curveTo(17.8, 18.2, 13.5, 20.2, 9.5, 19.0);
                    moon.curveTo(5.5, 17.8, 3.5, 13.5, 4.8, 9.5);
                    moon.curveTo(5.8, 6.4, 8.6, 4.4, 11.8, 4.2);
                    moon.curveTo(9.8, 7.5, 10.5, 11.8, 13.5, 14.0);
                    moon.curveTo(15.3, 15.2, 17.5, 15.4, 19.5, 14.5);
                    moon.closePath();
                    g2.draw(moon);
                    break;
                }
                case CPU: {
                    g2.draw(new RoundRectangle2D.Double(6.5, 6.5, 11.0, 11.0, 2.0, 2.0));
                    g2.draw(new Rectangle2D.Double(10.0, 10.0, 4.0, 4.0));
                    g2.draw(new Line2D.Double(9.5, 3.0, 9.5, 6.5));
                    g2.draw(new Line2D.Double(14.5, 3.0, 14.5, 6.5));
                    g2.draw(new Line2D.Double(9.5, 17.5, 9.5, 21.0));
                    g2.draw(new Line2D.Double(14.5, 17.5, 14.5, 21.0));
                    g2.draw(new Line2D.Double(3.0, 9.5, 6.5, 9.5));
                    g2.draw(new Line2D.Double(3.0, 14.5, 6.5, 14.5));
                    g2.draw(new Line2D.Double(17.5, 9.5, 21.0, 9.5));
                    g2.draw(new Line2D.Double(17.5, 14.5, 21.0, 14.5));
                    break;
                }
                case ZAP: {
                    Path2D zap = new Path2D.Double();
                    zap.moveTo(13.0, 2.5);
                    zap.lineTo(4.5, 13.5);
                    zap.lineTo(11.5, 13.5);
                    zap.lineTo(10.5, 21.5);
                    zap.lineTo(19.5, 10.0);
                    zap.lineTo(12.5, 10.0);
                    zap.closePath();
                    g2.draw(zap);
                    break;
                }
                case CHECK: {
                    Path2D chk = new Path2D.Double();
                    chk.moveTo(5.0, 12.5);
                    chk.lineTo(9.5, 17.0);
                    chk.lineTo(19.0, 7.0);
                    g2.draw(chk);
                    break;
                }
                case SLIDERS: {
                    g2.draw(new Line2D.Double(4.0, 7.0, 20.0, 7.0));
                    g2.draw(new Line2D.Double(4.0, 17.0, 20.0, 17.0));
                    g2.draw(new Ellipse2D.Double(8.0, 5.0, 4.0, 4.0));
                    g2.draw(new Ellipse2D.Double(13.0, 15.0, 4.0, 4.0));
                    break;
                }
                default:
                    break;
            }
        }
    }
}
