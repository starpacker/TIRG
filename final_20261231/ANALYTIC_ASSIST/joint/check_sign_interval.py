from sign_interval import decide

def main():
    data={"lag":{"V":8,"variance":["1/2","1/2"],"mean":[1,1],
                 "cov_B_sigma_q":[1,1],"integral_LB_sigma_f":["1/2","1/2"],
                 "absolute_tail":"1/8"},
          "power":{"P_minus":[3,3],"P_plus":[2,2],"mean_shift_over_chi":[0,0]}}
    assert decide(data)["lower"]==decide(data)["upper"]=="1/2"
    data["power"]["mean_shift_over_chi"]=["-1/10","1/10"]
    assert decide(data)["lower"]=="3/10" and decide(data)["upper"]=="7/10"
    data["power"]["mean_shift_over_chi"]=[1,1]
    try:
        decide(data)
    except ValueError:
        pass
    else:
        raise AssertionError("accepted disjoint intervals")
    del data['power']
    data["lag"]["absolute_tail"]="1/4"
    assert decide(data)["interval_sign"]=="UNRESOLVED"
    data["lag"]["integral_LB_sigma_f"]=[2,2]
    assert decide(data)["interval_sign"]=="NEGATIVE"
    for v in [-1,0,8.0]:
        data["lag"]["V"]=v
        try:
            decide(data)
        except ValueError:
            continue
        raise AssertionError("accepted invalid volume")
    print("PASS: lag and power intervals, shift, unresolved boundary and input checks")
if __name__=='__main__':
    main()
