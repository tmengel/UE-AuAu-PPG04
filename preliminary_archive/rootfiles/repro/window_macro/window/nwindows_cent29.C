#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent29()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.9065,227.8704,3638.47);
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
   
   Double_t g_nwindows_cent29_fx1110[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent29_fy1110[8] = { 1528.32, 1451.52, 2634.232, 2250.216, 1820.13, 1390.047, 1021.396, 360.9439 };
   Double_t g_nwindows_cent29_fex1110[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent29_fey1110[8] = { 0, 0, 0.00241835, 0.006473864, 0.009182582, 0.01097255, 0.01333787, 0.005082611 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent29_fx1110,g_nwindows_cent29_fy1110,g_nwindows_cent29_fex1110,g_nwindows_cent29_fey1110);
   gre->SetName("g_nwindows_cent29");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent291110 = new TH1F("Graph_g_nwindows_cent291110","Graph",100,0,185.8);
   Graph_g_nwindows_cent291110->SetMinimum(1);
   Graph_g_nwindows_cent291110->SetMaximum(3424.501);
   Graph_g_nwindows_cent291110->SetDirectory(nullptr);
   Graph_g_nwindows_cent291110->SetStats(0);
   Graph_g_nwindows_cent291110->SetLineWidth(2);
   Graph_g_nwindows_cent291110->SetMarkerStyle(20);
   Graph_g_nwindows_cent291110->SetMarkerSize(1.2);
   Graph_g_nwindows_cent291110->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent291110->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent291110->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent291110->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent291110->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent291110->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent291110->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent291110->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent291110->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent291110->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent291110->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent291110->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent291110->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent291110->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent291110->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent291110->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent291110->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent291110->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent291110->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent291110->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent291110);
   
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
      tex = new TLatex(0.55,0.75,"58-60%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
