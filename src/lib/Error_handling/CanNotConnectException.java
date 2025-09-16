package src.lib.Error_handling;

/**
 * @author GPL Software
 * @version "$Revision: 2530 $"
 */

public class CanNotConnectException extends Exception {
       
	/**
	 * Generated serialVersion.  I have no idea how this works.
	 */
	private static final long serialVersionUID = -6920930465050665497L;

	public CanNotConnectException(String message) {
		super(message);
	}
	
}
