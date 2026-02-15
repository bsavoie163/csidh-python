import ast

def get_secret_key(n):
    """
    Prompt user for exactly n integers until successful.
    Returns: list of n integers
    """
    while True:
        user_input = input(f"Enter exactly {n} integers separated by commas for Alice's secret key: ")
        
        try:
            # Try to evaluate as Python literal
            parsed = ast.literal_eval(user_input)
            
            # Convert to list of ints
            if isinstance(parsed, (int, float)):
                # Single number
                numbers = [int(parsed)]
            elif isinstance(parsed, (tuple, list)):
                # Multiple numbers
                numbers = [int(x) for x in parsed]
            else:
                print(f"Error: Expected numbers, got {type(parsed).__name__}")
                continue
                
        except (ValueError, SyntaxError):
            # If eval fails, try splitting by commas
            try:
                numbers = [int(x.strip()) for x in user_input.split(',') if x.strip()]
            except ValueError:
                print("Error: Invalid input. Please enter integers only.")
                continue
        
        # Check we have exactly n numbers
        if len(numbers) == n:
            return list(numbers)
        else:
            print(f"Error: Expected {n} integers, got {len(numbers)}. Please try again.")