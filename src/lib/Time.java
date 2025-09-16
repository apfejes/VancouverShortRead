package src.lib;

/**
 * A Simple utility for timing events.
 * @author afejes
 * @version $Revision: 2839 $
 */
public class Time {

	
	private Time() {}
	
	private static final int MS_PER_MIN = 60000;
	private static final int MS_PER_SEC = 1000;
	
	
	/**
	 * Tells you how long a certain block of code took to run. To use this, do
	 * the following:
	 * 
	 * long start = System.currentTimeMillis(); 
	 * <insert your block of code>;
	 * LB.debug("  - took " + TimeTaken(start));
	 * 
	 * @param startTime
	 * @return
	 */
	public static String TimeTaken(long startTime) {
		long time = System.currentTimeMillis()-startTime;
		return ((((time/MS_PER_MIN) > 0) ? (time/MS_PER_MIN) + "min" : "") 
				+ ((((time % MS_PER_MIN)/MS_PER_SEC) > 0) ? ((time % MS_PER_MIN)/MS_PER_SEC) + "sec" : "")  
				+ (time % MS_PER_SEC) + "ms" );
		 
	}
	
	public static String TimeToString(long time) {
		return ((((time/MS_PER_MIN) > 0) ? (time/MS_PER_MIN) + "min" : "") 
				+ ((((time % MS_PER_MIN)/MS_PER_SEC) > 0) ? ((time % MS_PER_MIN)/MS_PER_SEC) + "sec" : "")  
				+ (time % MS_PER_SEC) + "ms" );
	}
	
}
