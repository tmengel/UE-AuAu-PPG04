#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent11()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.8755,227.8704,3638.294);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_nwindows_cent11_fx1092[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent11_fy1092[8] = { 1528.32, 1451.518, 2634.104, 2249.824, 1819.578, 1389.46, 1020.634, 360.6578 };
   Double_t g_nwindows_cent11_fex1092[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent11_fey1092[8] = { 0, 0.001203242, 0.01000232, 0.03010574, 0.04452469, 0.05314161, 0.06475309, 0.02763668 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent11_fx1092,g_nwindows_cent11_fy1092,g_nwindows_cent11_fex1092,g_nwindows_cent11_fey1092);
   gre->SetName("g_nwindows_cent11");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent111092 = new TH1F("Graph_g_nwindows_cent111092","Graph",100,0,185.8);
   Graph_g_nwindows_cent111092->SetMinimum(1);
   Graph_g_nwindows_cent111092->SetMaximum(3424.336);
   Graph_g_nwindows_cent111092->SetDirectory(nullptr);
   Graph_g_nwindows_cent111092->SetStats(0);
   Graph_g_nwindows_cent111092->SetLineWidth(2);
   Graph_g_nwindows_cent111092->SetMarkerStyle(20);
   Graph_g_nwindows_cent111092->SetMarkerSize(1.2);
   Graph_g_nwindows_cent111092->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent111092->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent111092->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent111092->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent111092->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent111092->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent111092->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent111092->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent111092->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent111092->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent111092->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent111092->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent111092->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent111092->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent111092->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent111092->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent111092->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent111092->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent111092->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent111092->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent111092);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.55,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.55,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.55,0.75,"22-24%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
