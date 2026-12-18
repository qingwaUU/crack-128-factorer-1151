"""Fast factorer for up to 128 integers below 2^62.

Pipeline per remaining composite cofactor: a short Brent rho
budget, Pollard p-1 (stage 1 by built-in pow, stage 2 prime-gap
walk), a second rho budget, Williams p+1 (Lucas ladder stage 1,
baby-step/giant-step stage 2), then rho to completion.  Small
factors are stripped with one primorial gcd; primality is a
Baillie-PSW test (strong Miller-Rabin base 2 plus strong Lucas).
Pure standard library.
"""

import math
import os

# Prime gaps after 1009 up to 40000, hex encoded (one byte
# per gap; every gap is below 128).
_GAPS_A_HEX = "0406020a02060a020a020612040204060608060616020a080a0606080c04060602060c0a1202040602060402040c020622060608120a0e04020406080402060c0a02040204060c0c080c060406080408040e040602040602060a140604021804020a0c020a08060606120604020c0a0c08100e06040204020a0c0606120210021606080604020408060a020a0e0a060c0204020a0c0210020604020a08121804060810020408100204080606040c021606020604060e0604020604060c06060e04060c0806041a120a0804060206160c021008040c0e0a020408060604020406080402060a020a08040e0a0c02060402100e040608060412080a0606080a0c0e040606021c020a08040e04080c060c0406140a02101a04020c06040c06080408160204020c1c020606060406020c040c020a02100210061410080402040216080c060a02040602060a020c0a020a0e060406080606100c02040e0604080a0806061606020a0e040612020a0e04020a0e0408120406020406020c0414160c02040606020616020610060c02060c100204060e040212180a06020a020a020a06020a020a06081e0a020a08060a12060c0c02120604060612020a0e0604020418020c061008060612100204060206060a060c0c1202060412081804020406020c040e1e0a060c0e060a0c02040608060a02040e06060406020a02100c081204060c020606061c060e04080a080c12040204180c06021006060e0a0e041e060606080604020c06040206160602041202040c0206041a060604080a20100206040204020a0e0604080a06140402061e04080a060608060c040602060406020a02100614040c0e1c06140412080604060e06060a020a0c080a020a080c0a18020408060408120a060602060a0c020a06060608060a06020606060a08180616021204080a1e081204020a0602060412080c121006020c060a020a02060a0e04180210020a020a1404020408100606020c100804061e020a02060406060806040c06080c040e0c0a18060c06021608120a060e0402060a080604061e0e0a020c0a0210021218120610120602120406020a080a0606080406020a020c040606020c040e120406140408060408040e06040e0c04021e041806060c0c0e0604020412060c0806040c020c1e100206160e060a0c060204080a0606180e0604080c120a020a0204061406040e0402040e060c180a06080a021e0406020c040e06220c08060a0204140a0810020a0e04020c06100608040804060806060c0604060608120414040c020a06020a0c020414061e0604080a0c06021c02060402100c02060a08180c061206040e06040c08060c04060c060c02101404020a1208040e04020616060e06060a06020a02040216020406060c060e0a0c060804240e0c060406020c060c10020a0816020c06040612020c06040c08060c04060c06020c0c040e061006020a08120622021c021606020a0c020604081606020a08040608040c120c14040606080402100c020a080a0204060e0c16081c0204140402040e0a0c020c10021c0816080406060e04080c060604140412020c0604060e120a080a20060a060602061006020c061c020a08100608060a18140a020a020c04061404020c120a020a020414101a040806040c06080c0c0604081602100e0a060c0c0e060414040c06020606100816021c08060414040c181404080a0210020c0c220204060c060608060402061804140a06060e040606020c060a020a0614041a04020616021804060204061806080402220608100c020a020a060804080c16060e041a04020c0a0804080c040e0610060804060608060a0c020606100806060c0a020612040606060c1208060a0812040e06120a080a0c02060c0c2404060804060204120c060806060412020402180406060e1e0604060c0614040804080606041e020a0c080a0818060c040e0406021c0e10020c0604140a060606080a0c0e0a0e100e0a0e061006080610140a02060402040c020a02061606020412080a0816020a120e04020412020406080a021e041e020a02120412060e0a020414240604060e04140a0e1606021e0c0a1202040e061612020c0604080408060a020c120a0e100e040606020604021c021c060204060e040c0e100e0406080604060606080408040e100806040c0810020a0804061a060a0804060c0e1e040e16080c0406080a060e0a06020a0c0c0e0606120a060812040602060a020a0806060a02120a020c0406080a0c0e0c04080a060614040e100e0a080a0c0212060c0a0c0204020c060408042c040204020a0c06060e04060606080624120406020c060606040e160c02120a061a1804020402040e04060608100c022a0402041806060212040e061c120e060a0c02060c1e060406060e0402180406061a0a12060806061e040c0c02100206040c120206041a0c060c0418180c06020c1c0804060c0212060406061410020606120a060204080606181006080a060e16081006020c040216081222020612040606080a0812060402040810020c0c06120406060602060c0a140c1204060210020a0e041e020a0c02180610080a020c16060210140a020c0c120a0c06020a02060a12020c06040602181c0204020a02100c0816020604020a06140c0a080c060606041202040c12020c060402100c0c0e040812040c0e060604080604140c0a0e040210020c1e04061814180a080c0a0c060c0c0608100e06040624140a1e0c0204021c0c0e0616080412060e120406020622120210061202180402060c060c0a0806100c080a0e28060206040c0e040204020408060a0606020606060c06180a020a060c06060e06063414060a020a080a0c0c0206040e10080c0616020a080616021606080a0c0c020a060c02040e0a020612040c08120c06060406060e04020c0c040612120c02100c08120a1a040608060604020a1404060804140a0222020418020c0c0a06020c1e060c100c0216120c0e0a020c0c040204060c0210120228081006080a020412080a080c041202120a02040204081c0206160c060e1204060806060a080402120a06141608061e04020412061e0204080604060c0e220e06040206040e0402061c020406080a020a020a02041e020c0c0a120c0e0a020c060a060e0c040e0412020a0804080a0c1212080612100e06060a0e0406020c0c0406060c0210020c06040e0604020c120424120c0c02040204080c04240612020c0a060c18080606100c02120a140a020612040228060210020408120a0c06020a0804060c020a120806041404062406020a0618060e100612020a140a08060406020a020c040204080a060c120e0c10080610080402061218120a0c02040e0a060606120c021c120e100c0e180c1606020a080402040e0c0604060e0402041e0602060a021e16020406080606100c0c06080402180c04060806060a02060c1c0e06040c08060c04060e060c0a0606080606040204080c040e120a02100614060a08041e240c08160c02060c1006060212041a0408120a080a060e041416120c081c0c060608060c18100e040e0c060a0c14060408120c120a0204140a0e0406020a1812020414100e0a0e06040614060a06020c061e0a0806040608280204020c120406080a061212020c10080604060602340e0414100204060c02060c0c06040e0a06060e0a0e1008060c0408160602121606021206100e0a060c02060408120c1002040e04080c0c1e1008040206160c080a0606060e06120a0c020a02041a040c080412080a0e100606080a0608060c0a140a08040c1a12040c12061e060806160c02040606020a020406060206161206120c080c060a0c0210020a020a12061404020616060612060e0c10020606040e0c04021210240c060e1c020c060c060402101e0818061e0a021204060c081602061612020a020a1e021c060e100614100206042004020406020c0406060c020604060806041404200a081002160204060806100e0412080414060c0c060a020a020c1c0c1202120a080a30020406080a020a1e0224060a060212040608100e10060e04140406020a0c02060c0606040c0206040c0608040206120a06080c061602060c12040e060414061008040816080c0606100c121e08040204061a040e18160602060a060e06060c0a06020c0a0c0812120a060810060608101404020a020a0c0608060a140a121a04061e020408060c0c1204081606020c2206120c06021c0e100e040e0c04060602240406140c1806160210120c0c120206060604060e040216080c060a06080c120c060a02160e06060412061416020c18041212021602040c080c0a0e04021210260606060c0a060c080604060e1e060a081606080c0a020a02060a020a0c12140604081606061e060e060c0c060a020a1e02100804020612040206041a0408060a0204060804061e0c02060604141608040204480804081602040e0a020414060a1206141006080604140c160204020c0a12021606121e020a0e0a081032060a080a0c06120216060204060806060a12021602100e0a06020c0a14040e0604240204060c02040e0c060406020604140a020a060c02180c0c0606041802041802060406081006020a0c0e0622060e0604021e160804060804021c0206041a12160206100602100c020c0406060e0a06080c0412020a081006061e020a12020a0804080c1828020c0a060c020c04020406120e0c06040e1e04080a08060a1208040e1006080406020a020c0402040608040620180a08120a02060a020412060c021002160606081204120c08060414061e160c020612043e04020c060a020c0c1c02040e16060206060a0e04020a06080a0e0a06020c1612080a120c020c040c020a02061206062206020c040612120210060608060a12080a080a0204121a0c160204021606060e1006140a0c02122a041802060a0c02060a0804060c0c0804060c1e140618060a0c020a140606040c0e0a120c08060c040e0a020c1e10020c06040204061a04120204060e360634021006060c1a0402061606020c0c060a12020c0c0a120c0608060a0608040204141806060a0e0a0216060e0a1a0412080c0c0a0c0608100608060616020a140a062c12060a0204060e041a04020c0a0804080c040c081608060a12060608060c0408120a0c060c02060402100c0c0e0a0e060a0c020c060406020c041a0612060a0602120a08041a0a140610140c0a080a021006140a14041e0204081002120402060a120c0e120610140604080604060c080a020c060402060a02100c0e0a0608061c0206121e2202100c02121006080a080a080a2c060604140402040e1c0806100e1e061e040e0a06060804120c0602160c08060c040e0406020412140610261002040602282a0e040602180a0602120a0c0210020610060804020a06080a021210080c120c060c0a0606120c0e04020a14060c06101a04120204200a08060406060e06120402120a080a080a020406020a2a080c04061202100804020a0e0c0a1404080a260406020a140a0c060c1a0c04081c08040818060a0806100c080a0c081606020a02060a06060806040e1c081012080406"
_GAPS_A = bytes.fromhex(_GAPS_A_HEX)
# Primorial of the primes up to 30000, hex encoded, for the
# batch gcd strip in main().
_P30000_HEX = "0197749c2c86bbd71b490f57ddc5d88feb9e792b1f30781e95ab4ff4ffd6777feb3120f1269b0d69f88eaa09fc6e96045564b12b30429a4954446b68fc3e75233e2b0aaf5f4a9a090f8aa06abb2a4b06d86b7bcfc1b30643ec46fd4b9a4604c4f87826f18d28b8118d4840f1bb5be99f46f6e26071c14582e1f952bdf09b04d92a6bb009f27e233a7c1ea4745cf6b3e5a755ba54ce96a35e87ee535d21f2deb36c66e5db456eba25558df91a10f90c6395e49071fedd059051218ce41bfe23282ab35c00385a2d06895b56a74a52c7e79b643a8c7c3a85e8ce15e0fc081d4f507359e7debadbb4f7f44c4bd12e8d4d91d031ab23b24d17050ab25b35aa2e30479febfa3c6947e22088695b9cad797b28ade61db0b35baba06a1d3d6f1ca86b9d56e230abe91dc2a159b7fbef894c23904c09ce78edd8bd302d80f0bec0c9463855e7b1e4fc31a985289658fdb479a862bc2dbd571c44adf771291a1d158101f692105f8d005d58ec45488c37bb04575917e73d0c34c74cf5d2c1463ef7da19e5e7e1fd638ff2770ab3457716f6f0fff77e387a98411ba2ed001c99402e9e876a17201cb7c77137afd3dd9a7175181b45fa6e991d83308adb8fe67eb720a334afe060d6e0ba3cf092fa409f34f2b97466bbfb6990f4f58dc5bd879d4cef5a00588bf9b2a7ed9fbf33b3387016662789eab65542ec980426a982cc10d936ea02671d4b894edcfe48250054642c5d5cb4212918c59145ffe86acc8097729431344077749be5d43e2941e10b244251756ed041ad42b4976c7558ee9c0247749d65d1013c98f276bbaed760217e4f5921ac20da2c1ae38bd6209cf380d3ab1b0f7c4177a7486ae2780684266c165b427cd67f6a8309896eb7cdb3e813ff515fc78ff7ea92e32819bb03d3691ee04e80772f8457b4472d808841692962208f36c9ec49f9d52f69c293e5d3fce1f6209131c8cdcb7a6d836da141844da1cbee23b8316d7e6bc749cd9f05e4e034d969e75f2bdec1e69f1f1106d5611c824d4c219cf7eda6fe237526429b399671f67b7214ad949bdc16c89235d9f7790cc5f8a66a2bd98f28ebeddeeb4198b48884dd1e8aa0dde6c207bf396283b818522842ed8ede9a59a47b7cf251700a9f21037ea693229b4d12561140ef22150ab96d8040039487ede369e97803f750eb44c591b03c6402364fefcf721fc94058fda0e6a161c5b8e705f41654ba1de74812c6eb53bcdcd70740043681f6c785803b71e50bb0a24ee1d4e62f0d2033bb5348f7bff004fbbb990acbeb442dc8271d8e011b4936d9704d115454c34152a9bdf52c7d355c34d35247ef26f5a1f112945aa5b42abdcd028dfbee131ab71f679dfc6a59de7815d9257f259aff83ee0d215efa923c90390e1aa9f52405c57794b095c9a98a5028d673d0d3b10c35060d052906a70e3d83f74803cf486e897b8f4fe8f6d8f35ac5324b4672f8ed02444bc762024dccf96e3d05f1bb55fdfaa887e9077cc4a85ca8507e09f029258d608b283748b7bda1883c304e8f3458c58c9adb0375c4e5b3d4e932989a2f5d5e99560f92dbf2b75645423a1fa53bbdcde6beccc9cb6b675951082e470967d98f84f266a6eabc609cd0d31a6de1b4f170f60d024dceee569536268da95ef3406e6cf34ce093f47fd0f990c716d8b4fecc85d79eb924e7368bfc24a727526d28228b3174938604b3bf2e3ad4be92913abbbd110fb88f804eb6b9dc0d12e6443c675599636141a50ada2165f82bd135ab2249ee1f370cba9d9200cae2cf2ad5eabece5230cc351c38e68b5eca50c6c371f40b44e43e81a53aa8ef3520f63576d3b23382c10394c2723ef38c52c65bcc0059890deee37399a32e3950bc8e7c7dc75eade3a650d426d04a75fe90f959afd96924e01568e1d7a7f0446ab39d67d8e85fc5c58e671b17a101fa358d697d2c36154b787119b1ca9c492b64d98e7579345d790c05239c2c7d921b620103383cbce24f22b4ab15977cd8f8d8e8dee55c086ad6c8bd8ba9a7cd7955057dfa6fd99be88c03e050d6a0cceb99cad8fa517ecf06e3a3dfffb0474716b4e7b6da5b0f206d27a7590fe04f7e7513026448295f5edb82fb3b79bfb99185c87b43777bf93d5338f5c0e5e022fa26259f8920b23d2bc21ed33ed711b7410fc04c9dfb217139abcb7144c4bd4a8f66b199b28697dd210809af12fc64147326abcf421696b41239d507e1e69c3c84703f7bfa4c6549a711c2ed25eeef7993106df79ed8700f542a86d06df30530f49c3fe38328d18d5723fd5475027a42fad82f7c5626821aee48e8ebc22f70f92fcaf7ad6f84c08e99f0a11c019e46cbd808200b30b781e887fd47c536317a963821fab71dfd39638ab087bc8393ffac9ec2f7848d7e2bb02d03e1b3afe2bf8d85df3a0dd4cd3b1428fe006a18cfc88b14b4b5d08c5ee54e956e429beb8108ebafc4d134cd32fc83224b115d3e4ed2e74b4b6f3995a87ee3757b67686d0a5c89863c6bca5ceeef5a7d78141f73b19e655d8368adfcb8e2f709b9764b64e65c505bf1c4bf5fad8162c31c3e8c357065155f966e9f214d2bca8aaca2b2dc8730fd98b40df616b8bf94060915cdbd5570b59d09369c376ce564107716bdb42557210e4d64b6617d44d4b0928f723aa69a595f05ecae5467564ab20eff65ce14a442d54eddacb68c9d38b6576e37c96467f57cd1970c7ce291721cfa33e56337b16055416d5e090bbe53dd7db70664f45c3d285ff281ce664c7dba95c3637b7c1cf0e14c113f8a353c19ba2fd281699c04cb78ceebc46ad4e9d0e329538c095fd8aa20f43596bdfae4e8b365a20f9b527c09f5558c322f3cec8271c838f3dd18c13ff3a94a8b2c213a3497ec2332875177ffcc5cd5275138853d9283d2bd2357536e60b10941ea19f787060ce27edd9e9fe338ac70797607b98f4915414aeb1497ae46d1a97062863222e1cc8566df9f67f0d406362091368148c61e7cb2e3d0e77bedf73a8fb0cecb6442f73b8f818277b7e3b7ed36803be8444ab99ff50d6638c4ba04bef26156686cd21a95a122a2d84e903d12aa378c9ca66db4f287f6f6fc280363a0009ed8416b2d3cd40d60994d26c3a83a76ad0f706698476c8fa1c754cdf3a1b798ee52089bac9ae2f211c8a18cafd4f7d16076122efdb0204f7cb73f8af4be44710aa2ed989a383a2f259511db7a3451d7dcc9d74ebd2feab7b370c2d27fdf72d96868dc5f77002d3ed8f341bf3c2d0e2739c532f5a6e8e514765cec30698275db690e2bb54eaf2f6484e90a5ca22e797e3ff42da0d2cacb30c8892b9bf7fcd4cdefac4c230bff70dce4dd7ea9887e176761f6f5becfea82f76bed80b787c9374c1aa429f995ab57123bdf89494e3ace29d8e21b61c439ceef1f1a4d78e2eadf9785492403575b37f784f9ccd884a206cd21b32ff040a5adf7b6414722417c3401dba3a06c28f60255da0d2adea65a0cc0fb208ef8bd42c179b2e12b0de9ac651feecdc8aecda6143c8cf7f9cd7b5356e387d54eb2fdf8283667d688b2c092f2300431e480273dc06320e3b1c01f890e45fbf3c64729a7e5dc47d276d3ec8c957ccf130e243ee53f64ea5594af60091946859251ac5dcc98752238e2f6c19f97b8ae8f5118a203906909977bfaa5082abd5fc8b14453765c5c3e692df810ed239cc9033250a9d80e1deb45eccfd0633eb77eeee3078aa58e3e378a5902beafae0b128d932010ae2c3f5892126adf4ca785d99886a9216da5181a6e5a79f19fbc6d3b9f63a215ec8678a0a988cbad99a1cc95894d17ab308b5ba660271ab6f2d85ee471bfec9c6726146b66b5bc5e380fed8e991737e1be5923c57a1cd4401bbd6e447aacd77e0a9d534f4aade3077db501155f4fc693f9fe870174ca9bcb2f0d143d92e2c65a5d50fc045a5549918154b694121599235c9910406bf52c25fec32fd4fc1d14bb805047f048a7fe31f560c43347be73ddbf03631d8a2fe0165e1c9e3974c6617f6e35f66e86c1747e31a216c72207dce40d718d21965984a60b6945ae753a21bdbf23be4c061211f6b6c728c7f111e5d770594818c91edfa98dd6ef55ee19a1f3dd5e687131aa3bfecb6512238426deef8a5429d3617a78851fcf07c7a3d219406cda84e9ea683847e93ec6bc9acc46ebaefa4ea3fda62de717c7ff37d0c2541f5db830cb4db4fa66b40c47bb2c6169593f768d37f2393d00ee0ca64fc5c7710eeabd9c33c18d8fe529f0e056da6ab52dcb4ec5005f259afc7960e286d2045ba2bc706b726dd4b1813fa9407022a25c4467cd480132ed9265fd8dadf93bad51f8d9e2141ac1ab1d84e94ae3cf5eef94ce35fd9ae0c9d551a5c5788bc92e3bb547ae3a03661f8c3750b03cf901bb2a8ead1e094ab7c07c428829a98b6cb49de0be794a72242c6c27c63a30e5763f0f3eae463428f86068bc707bdba80f650c05c74ea4e0ab67e2070f85873d2a83c302e08f3a77f114d3b6ef4c6d068044d023a645680244a09a2fc62d11113cd6494d5c00ef953dd88b554c3a0593e1d0529cf714abd944b3865ec8c6269a66765064f31a6df2b7835f0ee515596cd6897bce14eef0880181d2e432c48c60800d325c37184fd2386da377d2f046a74f69fc9da10e76248440ef174582a54826528ff67f0d14961df21e2c42a12b1e11bddd68bd4dcf0a5c3fdf0f6c09909a14313d287652f0b97f28e9fca59e7f831898a77eaa07793232cbbd4536611b707592e26bada8004a4beaf95c85b9eb7e5329d142ea38a2d176f674a1564baf54098edc7cee97101eadbca27cc09cf6d38b9da029a44d5e58869d180371c62d91d72b7b6a7bdbebbe445dd3830b1fab37245205e5f6311fa8c94f4198233df31f3289d1d56155eacd4c56c6d2ef3eec5ea120b2ab7a7b36a93371c85890e7ecceb86a857971c7c397432d923beaca945d3348cf3246e5b2902f2df64434ccb050dc40d7235659f6f318f9a4ba8920f5b08852da819b489330cae6d0c55613de53566e59bda5836ce7e13ea4d23df39f74a8e3e0423d72e188e966500892ffa4ae3e5ffdfdea7ce2bd567d1ca83af8877528f20a9e5c58d478a74b271378059363184f0c35249436cf92fa25495350d54a833afa0d751ecd879b79e37af438f0b25eb5c2ab68f17686736e1a0ef246276c066122b5a866a769887d99f51298def1a39f09b9f627507754fdc8af96491c9c69ed7d4af9e991b7be721868ec58982d032fb99cc52e1b0875265ebb1345bdcf908f3c6b625538b0444b189908d3bc73f610df3e15d0dafcc87cdd34020e315e7156bd5b7b57ad1df7d280c9382534905f378544c6e90cb4f086b9cd2d4cdaca993ca6665a301f8073807980c78d28f0c24b2eeda6119f0e7c4b15ba286458dfa5c2c80959ca77bca860a8a0d6d054be92056a1314a8ac9f5aa0ce22532c2aecd95d83313d51e572a3103bc03787854b06df7213b258c01ff94246d23b6e585ef79908c2e303884407bb6961070114f236cd708c57215b8665e76576896f2e3a53a213d4c237385544ffe2b901aef03f2190da8e86e5b2e2de73cbe7cdc655766c384ca61a62d2bdcaa52e96dd8f8c82a35fcdbb97de84da12eefc57cd32884e0c38ae4377f1165faf27e82adcf78d05853f9e14a85332b450b1c527acdc530364d7c39f9149af07eb4f1f01f1ca1574418a6624e256dd06781bc1a20232c5e6d666b7e554bf1dbb6e3ca44139ee803ecfc85b24066fea144809f99e3b296662e559adc4d36229275cd6291090889c1202ce7a7e48500e114d9ec498dad7afeebc06aaab952bc2f1214d78bcf0cb3d460f61dc07deaf4041228c53e6d1df620eeb08a59edaee0f4268e5f9916f1004002e38a467ab8b7dd01fcf5cda822f6057cd817d994f60a43c2e0ce59b8e883e7229e6e2e272fdda85afc09bda808f6f0760813f58312579558a4c997a1ba934122b96100df70a87a4ff6a96dbb6b95e811b356b8cb468d2b3f1a90982e038f650b165a66ce09b9b970579eb1481c3600666318df43dafcdb22c19a81e5f3069a3c209750b1c1d486529add5f55a930abbc863f4ca5b019b5151fcd81ecfb252a6040d96b6cf0e389c3aacd89f775ca05b431f45d19374d673bd0ea6fdcf2b301d8a0af3e9df24fcd8b4aff91dd00439d274042e7c2f3502ae768d37b789f622e0b3e677b885633a0fc1b354bd62a0db59e3c179f9b093bc9e1f6a59d04fd1c63ba0eb12911b519deb2d1079af3a4e7f4ad4396d994bda3c27193c07bd84c4de5bb5507d9f1ed6ea6e446ccddf8b03e09d669fe982ac2ad14cf66ced25fc3961abbc94c56e6ca0a8533ecb762bb85c34c5e89dad55b2ddc07a8bb861891f82d01298335b78036c24378223111c211ddc378196dc091c0bb09bedad429a024832d1dfc3fb34eb2859bcd94a49f1df35f1b46ce21db8944ede3aa7c1ea0aaabf5adadd500da4d8a8c269f08895ceeed5534feaf0a945fdf15c16fa71273273011bb11ef5e4d46ff139a8f082289e7287a37ef703559036c688dbbb4f5f143e5370a79ae9b0fb6b19cb4c2f0ade223a3db1d539ffe1049aef2cec66f6f04f1ce061c134e71e22ca6fe20af9c8ec6326afbbe5bb3efb90eb27c6e61c4b225603f13987edeba022030f291a4329327043d616f81c874a0d02c215c1b0b65010c1c1d2eab0dd176c334207071c5e542a94a871d28b940713f77fe130d796981b5032e783ae6856135b70a34fe10458997bd4aa4cbd872f500e5cd7fd788c271ddade604ee789ec40b9e5b7af28d957f4d312d2a91184ea772c017a6efaaadf3f17d8bdf0f2b9d05c2df1f46af462c5bb08084be2de051f439a9029f83d9e416c0bd0e92eec395330e95b747afd29387db1a66d9916920d2915dfb9da664fa90f6d4175fb3dd14c46b11a44e53241d00b788b4caa290250b74e99cd84512161e267505046ccfb81f22f6a03e6e2af9b9de3b2422b60f48b94533642a63235961a76c53e95f500670df1f5ad82a3ba589a68ae6dbab8502c89c56a3af25c26e17c406e65eee93da0930b9cc497d5c13b23f64b32950ca13473740330c4f5b8e927faa40316d38f044bfff18e3d15de081a37246430fe23a52b3fd12bbf0b693632d11a6cc32e2f7eaf03aa60a533f37adeca51013cf6e5e323002f1778363eea5a6ae2535a9d0c1d83a6988e1a47ef1248e7ee1aad7cfd39ebfb2b87643a2bafd5caa3491d4e5fe40f1dd910269a9d9683a0735c0d94f26c1f08cdcb1e112f58778795340eaa9b44f6f3ed46c57ebd973a11bc35f51be57aeb6a4e4eabb906979e49381e67d8089a25795c6696fb50bb1dce79a39d01332f322c4a844903763b7074f01e2f10855b79f31b413b76f2ffcfbae5790593c0a04c2bddb1563d2e882a590816bf1e19eddb99cae35a627128f26cd4f02b180c18ba52720afc4d51452c177786a0c608291f5a56e1966fadc7b3181c092759d18aa785f26dd92606a2d799b1b985469aaa916d9731c7561b49357e904c8abc296c929a5e8595addfbc714e7ab6478f93e8c73434574805baf85aae3a5ca220c4fb7fca26"
_P30000 = int.from_bytes(bytes.fromhex(_P30000_HEX), "big")

_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)


def _primes_upto(bound):
    size = (bound + 1) // 2
    sieve = bytearray(b"\x01") * size
    sieve[0] = 0
    i = 3
    while i * i <= bound:
        if sieve[i // 2]:
            start = i * i // 2
            sieve[start:size:i] = b"\x00" * (((size - 1 - start) // i) + 1)
        i += 2
    primes = [2]
    idx = sieve.find(1, 1)
    while idx != -1:
        primes.append(2 * idx + 1)
        idx = sieve.find(1, idx + 1)
    return primes


_PRIMES_1000 = _primes_upto(1000)


def _primorial(primes):
    out = 1
    for p in primes:
        out *= p
    return out


def _lcm_upto(bound, primes):
    out = 1
    for p in primes:
        if p > bound:
            break
        q = p
        while q * p <= bound:
            q *= p
        out *= q
    return out


_G1000 = _primorial(_PRIMES_1000)
_LCM_1000 = _lcm_upto(1000, _PRIMES_1000)


def _coprime_table():
    # _COP[d] is 1 exactly when gcd(d, 2310) == 1, for d <= 1155.
    table = bytearray(b"\x01") * 1156
    table[0] = 0
    for p in (2, 3, 5, 7, 11):
        table[p:1156:p] = b"\x00" * (((1155 - p) // p) + 1)
    return bytes(table)


_COP = _coprime_table()


def _jacobi(a, n):
    a %= n
    t = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                t = -t
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            t = -t
        a %= n
    return t if n == 1 else 0


def _is_prime(n):
    """Baillie-PSW: strong MR base 2, then strong Lucas."""
    if n < 2:
        return False
    for p in _SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    r = math.isqrt(n)
    if r * r == n:
        return False
    if n % 5 in (2, 3):
        big_d = 5
    else:
        cand = -7
        while True:
            j = _jacobi(cand, n)
            if j == -1:
                big_d = cand
                break
            if j == 0:
                return abs(cand) == n
            cand = -(cand + 2) if cand > 0 else -cand + 2
    q = (1 - big_d) // 4
    d = n + 1
    s = (d & -d).bit_length() - 1
    d >>= s
    u = 1
    v = 1
    qpow = q % n
    mask = 1 << (d.bit_length() - 2) if d > 1 else 0
    if q == -1:
        qsign = -1
        while mask:
            u = u * v % n
            v = (v * v - 2 * qsign) % n
            qsign = 1
            if d & mask:
                t1 = u + v
                t2 = 5 * u + v
                u = t1 // 2 if t1 % 2 == 0 else (t1 + n) // 2
                if u >= n:
                    u -= n
                t2 %= n
                v = t2 // 2 if t2 % 2 == 0 else (t2 + n) // 2
                if v >= n:
                    v -= n
                qsign = -1
            mask >>= 1
        if u == 0 or v == 0:
            return True
        for _ in range(s - 1):
            v = (v * v - 2 * qsign) % n
            qsign = 1
            if v == 0:
                return True
        return False
    while mask:
        u = u * v % n
        v = (v * v - 2 * qpow) % n
        qpow = qpow * qpow % n
        if d & mask:
            t1 = u + v
            t2 = big_d * u + v
            u = t1 // 2 if t1 % 2 == 0 else (t1 + n) // 2
            if u >= n:
                u -= n
            t2 %= n
            v = t2 // 2 if t2 % 2 == 0 else (t2 + n) // 2
            if v >= n:
                v -= n
            qpow = qpow * q % n
        mask >>= 1
    if u == 0 or v == 0:
        return True
    for _ in range(s - 1):
        v = (v * v - 2 * qpow) % n
        qpow = qpow * qpow % n
        if v == 0:
            return True
    return False

def _lucas_v(p, k, n):
    """V_k of the Lucas sequence with parameters (p, 1), mod n."""
    if k == 0:
        return 2 % n
    vm = p % n
    vm1 = (p * p - 2) % n
    for bit in bin(k)[3:]:
        if bit == "0":
            vm, vm1 = (vm * vm - 2) % n, (vm * vm1 - p) % n
        else:
            vm, vm1 = (vm * vm1 - p) % n, (vm1 * vm1 - 2) % n
    return vm


def _pm1_factor(n, lcm, first_prime, gaps):
    """Pollard p-1: stage 1 exponent lcm, stage 2 prime walk.

    The walk visits A^q for every prime q in the gap table and
    accumulates prod(A^q - 1) in chunks, one gcd per chunk.
    Returns a nontrivial factor or None.
    """
    a = pow(2, lcm, n)
    g = math.gcd(a - 1, n)
    if g > 1:
        return g if g < n else None
    powgap = [1] * 128
    for d in range(1, 128):
        powgap[d] = powgap[d - 1] * a % n
    cur = pow(a, first_prime, n)
    prod = cur - 1
    for s in range(0, len(gaps), 512):
        chunk = gaps[s:s + 512]
        rem = len(chunk) % 4
        main = chunk[:len(chunk) - rem] if rem else chunk
        for g1, g2, g3, g4 in zip(main[0::4], main[1::4],
                                  main[2::4], main[3::4]):
            cur = cur * powgap[g1] % n
            prod *= cur - 1
            cur = cur * powgap[g2] % n
            prod *= cur - 1
            cur = cur * powgap[g3] % n
            prod *= cur - 1
            cur = cur * powgap[g4] % n
            prod *= cur - 1
            prod %= n
        for gap in chunk[len(chunk) - rem:] if rem else b"":
            cur = cur * powgap[gap] % n
            prod = prod * (cur - 1) % n
        g = math.gcd(prod, n)
        if g > 1:
            return g if g < n else None
        prod = 1
    return None


def _pp1_factor(n, lcm, bound2):
    """Williams p+1 with baby-step/giant-step stage 2.

    Stage 1 computes V_k for k = lcm(1..B1) with a Lucas ladder.
    Stage 2 uses D = 2310: baby values V_{k*d} for d <= 1155
    coprime to D (one recurrence step each), giant values
    V_{k*D*i}; a prime q = D*i - d or D*i + d with alpha^(k*q)
    equal to 1 modulo a factor makes V_{k*D*i} - V_{k*d}
    divisible by that factor, so one product over the baby
    values per giant, then a gcd, tests every such prime.
    """
    p = None
    for cand in range(3, 300):
        dd = cand * cand - 4
        j = _jacobi(dd, n)
        if j == -1:
            p = cand
            break
        if j == 0:
            g = math.gcd(dd, n)
            if 1 < g < n:
                return g
    if p is None:
        return None
    vk = _lucas_v(p, lcm, n)
    g = math.gcd(vk - 2, n)
    if g > 1:
        return g if g < n else None
    half = 1155
    baby = []
    w_prev = 2 % n
    w = vk
    baby.append(w)
    cop = _COP
    for d in range(2, half + 1):
        w_prev, w = w, (vk * w - w_prev) % n
        if cop[d]:
            baby.append(w)
    vd = _lucas_v(vk, 2310, n)
    giants = [2 % n, vd]
    imax = (bound2 + half) // 2310 + 1
    for _ in range(2, imax + 1):
        giants.append((vd * giants[-1] - giants[-2]) % n)
    for giant in giants:
        prod = 1
        for b in baby:
            prod = prod * (giant - b) % n
        g = math.gcd(prod, n)
        if g > 1:
            if g < n:
                return g
            for b in baby:
                g = math.gcd(giant - b, n)
                if 1 < g < n:
                    return g
            return None
    return None

class _Rho:
    """Brent Pollard rho that can pause after an evaluation
    budget and resume later with its state intact, so cheaper
    engines can be tried between rho budgets."""

    def __init__(self, n, c=1, y=2):
        self.n = n
        self.c = c
        self.y = y
        self.r = 1
        self.x = y
        self.ys = y
        self.k = 0
        self.phase = 0
        self.left = 0

    def step(self, budget):
        n = self.n
        c = self.c
        y = self.y
        while budget > 0:
            if self.phase == 0:
                self.x = y
                self.left = self.r
                self.phase = 1
            if self.phase == 1:
                take = min(self.left, budget)
                while take >= 8:
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    take -= 8
                    self.left -= 8
                    budget -= 8
                while take:
                    y = (y * y + c) % n
                    take -= 1
                    self.left -= 1
                    budget -= 1
                if self.left:
                    break
                self.k = 0
                self.phase = 2
            if self.phase == 2:
                if self.k >= self.r:
                    self.r *= 2
                    self.phase = 0
                    continue
                self.ys = y
                x = self.x
                q = 1
                lim = min(128, self.r - self.k, budget)
                if lim <= 0:
                    break
                done = 0
                while done + 8 <= lim:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    done += 8
                while done < lim:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    done += 1
                budget -= lim
                self.k += lim
                g = math.gcd(q, n)
                if g > 1:
                    self.y = y
                    if g < n:
                        return g
                    ys = self.ys
                    while True:
                        ys = (ys * ys + c) % n
                        g = math.gcd(abs(x - ys), n)
                        if g > 1:
                            if g < n:
                                return g
                            self.__init__(n, c + 2, y + 1)
                            return self.step(budget if budget > 0
                                             else 1 << 30)
                if budget <= 0:
                    break
        self.y = y
        return None


def _split(n):
    """Find one nontrivial factor of composite n with no prime
    factor at most 1000 and n not a perfect square."""
    bits = n.bit_length()
    rho = _Rho(n)
    g = rho.step(512)
    if g:
        return g
    if bits >= 48:
        g = _pm1_factor(n, _LCM_1000, 1009, _GAPS_A)
        if g:
            return g
    g = rho.step(2048)
    if g:
        return g
    if bits >= 54:
        g = _pp1_factor(n, _LCM_1000, 80000 if bits >= 60 else 40000)
        if g:
            return g
    while True:
        g = rho.step(1 << 22)
        if g:
            return g


def _factor(n, cache=None):
    if cache is not None and n in cache:
        return list(cache[n])
    out = []
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        g = math.gcd(m, _G1000)
        if g > 1:
            for p in _PRIMES_1000:
                if p * p > g:
                    break
                if g % p == 0:
                    while m % p == 0:
                        out.append(p)
                        m //= p
                    while g % p == 0:
                        g //= p
                    if g == 1:
                        break
            if g > 1:
                while m % g == 0:
                    out.append(g)
                    m //= g
            if m == 1:
                continue
        r = math.isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        if _is_prime(m):
            out.append(m)
            continue
        g = _split(m)
        stack.append(g)
        stack.append(m // g)
    out.sort()
    if cache is not None:
        cache[n] = tuple(out)
    return out


_PRIMES_BIG = None


def _batch_factors(nums, cache):
    """Factor a whole test at once.

    A remainder tree over the product of all numbers gives
    primorial(30000) mod each number for little more than the
    cost of a few big multiplications, so every prime factor
    at most 30000 is stripped from every number up front;
    the remaining cofactors go through _factor as usual.
    """
    global _PRIMES_BIG
    if _PRIMES_BIG is None:
        primes = [1009]
        for gap in _GAPS_A:
            primes.append(primes[-1] + gap)
        _PRIMES_BIG = primes
    tree = [nums]
    while len(tree[-1]) > 1:
        cur = tree[-1]
        nxt = []
        for i in range(0, len(cur) - 1, 2):
            nxt.append(cur[i] * cur[i + 1])
        if len(cur) % 2:
            nxt.append(cur[-1])
        tree.append(nxt)
    rems = [_P30000 % tree[-1][0]]
    for level in range(len(tree) - 2, -1, -1):
        rems = [rems[i // 2] % node
                for i, node in enumerate(tree[level])]
    out = []
    for n, rem in zip(nums, rems):
        g = math.gcd(n, rem)
        if g <= 1:
            out.append(_factor(n, cache))
            continue
        fac = []
        m = n
        gg = g
        for p in _PRIMES_1000:
            if p * p > gg:
                break
            if gg % p == 0:
                while m % p == 0:
                    fac.append(p)
                    m //= p
                while gg % p == 0:
                    gg //= p
                if gg == 1:
                    break
        if gg > 1:
            for p in _PRIMES_BIG:
                if p * p > gg:
                    break
                if gg % p == 0:
                    while m % p == 0:
                        fac.append(p)
                        m //= p
                    while gg % p == 0:
                        gg //= p
                    if gg == 1:
                        break
            if gg > 1:
                while m % gg == 0:
                    fac.append(gg)
                    m //= gg
        if m > 1:
            fac += _factor(m, cache)
        fac.sort()
        out.append(fac)
    return out


def main(input_dir=None, output_dir=None):
    if input_dir is None:
        input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    if output_dir is None:
        output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in sorted(os.listdir(input_dir)):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(input_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    nums = [int(token) for token in data[1:1 + count]]
    cache = {}
    lines = []
    for factors in _batch_factors(nums, cache):
        lines.append(" ".join(map(str, factors)))
    os.makedirs(output_dir, exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join(output_dir, out_name), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()


