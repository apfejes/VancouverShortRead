package src.lib.Graphics;

import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;

/**
 * Library for generating Inkscape compatible SVG files - likely compatible, but
 * not tested, with other SVG viewers.
 * 
 * @author afejes
 * @version $Revision: 3503 $
 */
public class SVGWriter {

	protected Log_Buffer LB 			= null;
	protected FileOut fo = null;
		
	/** constants for SVG writing - ANCHORLEFT */		public static final int ANCHORLEFT = 0;
	/** constants for SVG writing - ANCHORCENTER */		public static final int ANCHORCENTER = 1;
	/** constants for SVG writing - ANCHORRIGHT */		public static final int ANCHORRIGHT = 2;
	/** constants for SVG writing - Saturated colour */	public static final int COL_SAT = 255;
	/** constants for SVG writing - half sat colour */	public static final int COL_HALF = 127;
	/** constants for SVG writing - rotate anti-cw */	public static final int ROTATE_COUNTER_CLOCKWISE = 270;
	/** constants for SVG writing - rotate clockwise */	public static final int ROTATE_CLOCKWISE = 90;

	private static final int DEFAULT_IMG_SIZE = 1300;
	
	private boolean blendGroup = false;
	private int TextAnchor =0;

	public SVGWriter(Log_Buffer log_buffer, String file_name) {
		LB = log_buffer;
		fo = new FileOut(LB, file_name, false);
	}
	
	
	public void create_header() {
		this.create_header(DEFAULT_IMG_SIZE, DEFAULT_IMG_SIZE);
	}
	
	public void add_defs() {
		fo.writeln("<defs id=\"defs1\">");
		fo.writeln("  <filter inkscape:collect=\"always\" id=\"Multiply\" color-interpolation-filters=\"sRGB\">");
		fo.writeln("    <feBlend inkscape:collect=\"always\" mode=\"multiply\" in2=\"BackgroundImage\" in=\"SourceGraphic\" />");
		fo.writeln("  </filter>");
		fo.writeln("</defs>");
	}
	
	
	public void create_header(int w, int h) {
		this.fo.writeln("<!DOCTYPE svg PUBLIC \"-//W3C//DTD SVG 1.1//EN\" \"../../svg11-flat.dtd\">");
		this.fo.writeln("<svg width=\"" + w + "\" height=\"" + h +
				"\" viewbox=\"0 0 1200 800\" mlns=\"http://www.w3.org/2000/svg\" " +
				"xmlns:inkscape=\"http://www.inkscape.org/namespaces/inkscape\">");
	}
	
	
	public void AnchorText(int x) {
		TextAnchor = x;
	}
	

	// ESCA-JAVA0138: ignore too many parameters
	public void line(int x1, int y1, int x2, int y2, int R, int G, int B, float stroke_wid, float opacity) {
		  this.fo.writeln("  <line x1=\"" + x1 
		  		+ "\" y1=\"" + y1
		  		+ "\" x2=\"" + x2 
		  		+ "\" y2=\"" + y2
		  		+ "\" style=\"" +
				(blendGroup ? "filter:url(#Multiply);" : "") + 
				"stroke:rgb("
		  		+ R + "," + G + "," + B + ");stroke-width:" 
		  		+ stroke_wid +";opacity:" + opacity + "\"/>");
	}
	
	
	
	// ESCA-JAVA0138: ignore too many parameters
	public void circle(float x, float y, float radius, int R, int G, int B, int stroke) {
		this.fo.writeln("  <circle cx=\"" + x + "\" cy=\"" + y +"\" r=\"" + radius + "\" style=\"" +
				(blendGroup ? "filter:url(#Multiply);" : "") + 
				"fill:rgb(" + R + "," + G + "," + B + ")" +
			((stroke>0) ? ";stroke:rgb(0,0,0);stroke-width:1" : "") +
			"\"/>");
	}
	
	
	// ESCA-JAVA0138: ignore too many parameters
	public void rect(float x, float y, int width, float height, int R, int G, int B ) {
		rect( x, y, width, height, R, G, B, 0 );		
	}
	
	
	// ESCA-JAVA0138: ignore too many parameters
	public void rect(float x, float y, float width, float height, int R, int G, int B, int stroke ) {
		this.fo.writeln("  <rect x=\"" + x 
		 		+ "\" y=\"" + y 
		 		+ "\" width=\"" + width 
		 		+ "\" height=\""  + height 
		 		+ "\" style=\"" +
				(blendGroup ? "filter:url(#Multiply);" : "") + 
				"fill:rgb("
		 		+ R + "," + G + "," + B + ")" +
		 		((stroke>0) ? ";stroke:rgb(0,0,0);stroke-width:" + stroke : "") +
				"\"/>");
	}
	
	// ESCA-JAVA0138: ignore too many parameters
	public void triangle(float x1, float y1, float x2, float y2, float x3, float y3, int R, int G, int B, int stroke ) {
		this.fo.writeln("  <polygon points=\"" + x1 + "," + y1 + " " +
				x2 + "," + y2 + " " +
				x3 + "," + y3 + 		 		 
		 		"\" style=\"" +
				(blendGroup ? "filter:url(#Multiply);" : "") + 
				"fill:rgb("
		 		+ R + "," + G + "," + B + ")" +
		 		((stroke>0) ? ";stroke:rgb(0,0,0);stroke-width:1" : "") +
				"\"/>");
	}
	
	
	// ESCA-JAVA0138: ignore too many parameters
	public void text(int x, int y, int size, int R, int G, int B, String text) {
		String t = "  <text x=\"" + x + "\" y=\"" + y + 
		"\" " + 
		//(rotateGroup ? "transform = \"rotate(" + rotateDegrees + " " + x + " " +  y + ")\"" : "") +
		" style=\"font-style:normal;font-variant:normal;font-weight:normal;font-stretch:normal;" +
		"font-family:Monospace;-inkscape-font-specification:Monospace" +
		(blendGroup ? "filter:url(#Multiply);" : "");
		if (TextAnchor == 0) {
			t = t.concat("text-anchor:start;");
		} else if (TextAnchor == 1) {
			t = t.concat("text-anchor:middle;");
		} else if (TextAnchor == 2) {
			t = t.concat("text-anchor:end;");
		} else {
			
		}
		t = t.concat("fill:rgb("
 		+ R + "," + G + "," + B + ");font-size:" + size + ";\">" + text + "</text>");
		
		
		this.fo.writeln(t);		
	}
	
	public void BlendGroupOn() {
		this.fo.writeln("<g enable-background=\"new\" >");
		blendGroup = true;
	}
	
	public void BlendGroupOff() {
		this.fo.writeln("</g>");
		blendGroup = false;
	}
	
	public void rotateON(int degrees, int x, int y) {
		this.fo.writeln("<g transform=\"rotate(" + degrees + " " + x + " " + y + ")\">");
	}
	
	
	public void rotateOFF() {
		this.fo.writeln("</g>");
		
	}
	
	public void close() {
		this.fo.writeln("</svg>");
		this.fo.close();
		LB = null;
	}
	
	
	
	
}
