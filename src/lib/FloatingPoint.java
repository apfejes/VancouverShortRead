package src.lib;

/**
 * @version $Revision: 2932 $
 * @author 
 */
public class FloatingPoint {
	
	private FloatingPoint() {}
	
	
	private static final double EPSILON = 0.0000001;
	
	/**
	 * 
	 * @param a
	 * @param b
	 * @return
	 */
	public static boolean are_values_equal(double a, double b) {
		return Math.abs(a - b) < EPSILON;
	}
	
	/**
	 * 
	 * @param a
	 * @param b
	 * @return
	 */
	public static boolean are_values_equal(float a, float b) {
		return Math.abs(a - b) < EPSILON;
	}

	/**
 	 * Get the smaller of two floats. If they're the same, return the first.
 	 * @param a
 	 * @param b
 	 * @return smaller of two floats.
 	 */
	public static final float smallest(float a, float b) {
		if (b < a) {
			return b;
		} else {
			return a;
		}
	}
	
}
