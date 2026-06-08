package main

import "fmt"

func main() {
	var a [30]int
	for i := 0; i < 30; i++ {
		a[i] = i + 1
	}
	b := a[0:10]
	// var b = [3]int{1, 2, 3}
	b = append(b[:5], append([]int{111, 222, 333}, b[5:]...)...)

	fmt.Println(b)

}
