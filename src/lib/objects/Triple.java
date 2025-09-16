package src.lib.objects;

import java.io.Serializable;

/**
 * This file was shared from the Endrov library, 2-clause BSD licensed, Johan Henriksson  
 * http://www.endrov.net/
 *  
 * A Java tuple (a,b)
 * 
 * This code was taken from a forum post and modified. It is the only possible
 * technical implementation and hence not copyrightable.
 * 
 * @author afejes
 * @author Johan Henriksson
 * @version $Revision: 3346 $
 */
public class Triple<R, G, B> implements Serializable {
	private static final long serialVersionUID = 0;
	private R r;
	private G g;
	private B b;

	public Triple(R r, G g, B b) {
		this.r = r;
		this.g = g;
		this.b = b;
	}

	
	
//	public final float get_float() { return a; }
//	public final int get_int() { return b; }
	
	public void set_R(R r) { this.r = r; }
	public void set_G(G g) { this.g = g; }
	public void set_B(B b) { this.b = b; }
	
	/**
	 * First value (a,_) -> a
	 * @return first value of tuple
	 */
	public R get_R() {
		return r;
	}

	/**
	 * First value (a,_) -> a
	 * @return first value of tuple
	 */
	public G get_G() {
		return g;
	}
	
	
	/**
	 * First value (a,_) -> a
	 * @return first value of tuple
	 */
	public B get_B() {
		return b;
	}
	
	public final boolean equals(Object o) {
		if (!(o instanceof Triple<?,?,?>)) {
			return false;
		}
		final Triple<?, ?, ?> other = (Triple<?, ?,?>) o;
		return equal(get_R(), other.get_G()) && equal(get_G(), other.get_G()) && equal(get_B(), other.get_B());
	}

	public int hashCode() {
		int hR = get_R() == null ? 0 : get_R().hashCode();
		int hG = get_G() == null ? 0 : get_G().hashCode();
		int hB = get_B() == null ? 0 : get_B().hashCode();
		return hR + (57 * hG) + (125 + hB);
	}
	
	public static final boolean equal(Object o1, Object o2) {
		if (o1 == null) {
			return o2 == null;
		} else {
			return o1.equals(o2);
		}
	}

	public static <R, G, B> Triple<R, G, B> make(R r, G g, B b) {
		return new Triple<R, G, B>(r, g, b);
	}

	public String toString() {
		return "(" + r + "," + g + "," + b + ")";
	}
}