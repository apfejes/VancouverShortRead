package src.lib.Graphics;

import java.util.Random;


/**  
 * @author afejes
 * @version $Revision: 3344 $
 */
public class RGBcolour {
	private short r;
	private short g;
	private short b;
	private Random generator;
	
	
	private short MAX_VALUE = 255;

	public RGBcolour(short r, short g, short b) {
		this.r = r;
		this.g = g;
		this.b = b;
	}
	
	public RGBcolour() {
		if (generator == null) {
			generator = new Random();
		}
		boolean first = true;
		while (first || r + g + b > 725) {
			this.r = (short)generator.nextInt(MAX_VALUE);
			this.g = (short)generator.nextInt(MAX_VALUE);
			this.b = (short)generator.nextInt(MAX_VALUE);
			first = false;
		}	
	}
	
	
	public void set_R(short r) { this.r = r; }
	public void set_G(short g) { this.g = g; }
	public void set_B(short b) { this.b = b; }
	
	public short get_R() { return r; }
	public short get_G() { return g; }
	public short get_B() { return b; }
		
	public String toString() {
		return "(" + r + "," + g + "," + b + ")";
	}
	
	public String toHex() {
		StringBuffer sb = new StringBuffer();
		sb.append("#");
		if (r == 0) {
			sb.append("00");
		} else {
			String t = Integer.toHexString(r);
			if (t.length() < 2) {
				sb.append("0" + t);
			} else {
				sb.append(t);
			}
		}
		if (g == 0) {
			sb.append("00");
		} else {
			String t = Integer.toHexString(g);
			if (t.length() < 2) {
				sb.append("0" + t);
			} else {
				sb.append(t);
			}
		}
		if (b == 0) {
			sb.append("00");
		} else {
			String t = Integer.toHexString(b);
			if (t.length() < 2) {
				sb.append("0" + t);
			} else {
				sb.append(t);
			}
		}
		return sb.toString(); 
	}
}